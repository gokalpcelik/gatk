"""The deterministic annealing ADVI step on PyTorch, in place of the compiled PyTensor step function.

The variational parameters, the Adamax moments and the temperature stay in the PyTensor shared variables of PyMC and
of `FancyAdamax`, so that everything else (samplers, readers, writers, hand-over between tasks) works unchanged. This
class copies them to the device before a training phase (`pull`) and back afterwards (`push`).

Selected with the environment variable GCNV_BACKEND=pytorch, for models that provide `torch_log_joint`.
GCNV_DEVICE (cpu or cuda; default cuda when available) picks the device and GCNV_BLOCK the number of intervals per
gradient block (default 0, all at once).
"""
import logging
import math
import os

import numpy as np
import pytensor
import torch

from .. import types
from ..io import io_commons

_logger = logging.getLogger(__name__)

_HALF_LN_2PI = 0.5 * math.log(2.0 * math.pi)


def is_requested() -> bool:
    backend = os.environ.get('GCNV_BACKEND', 'pytensor')
    assert backend in ('pytensor', 'pytorch'), "GCNV_BACKEND must be pytensor or pytorch, not {0}".format(backend)
    return backend == 'pytorch'


def get_device() -> torch.device:
    name = os.environ.get('GCNV_DEVICE', 'cuda' if torch.cuda.is_available() else 'cpu')
    assert name in ('cpu', 'cuda'), "GCNV_DEVICE must be cpu or cuda, not {0}".format(name)
    assert name == 'cpu' or torch.cuda.is_available(), "cuda was requested but PyTorch cannot use a GPU"
    return torch.device(name)


class TorchADVIStep:
    """One Adamax step on the annealed ELBO per call, like `objective.step_function(score=True, ...)`."""

    def __init__(self, model, approx, fancy_opt, temperature, temperature_drop_per_iter: float):
        """Initializer.

        Args:
            model: a `GeneralizedContinuousModel` with a `torch_log_joint` method
            approx: the PyMC mean-field approximation of the model
            fancy_opt: a `FancyAdamax`; its moment tensors are created here
            temperature: shared scalar tensor of the annealing temperature
            temperature_drop_per_iter: linear annealing step; 0 keeps the temperature
        """
        self.device = get_device()
        self.temperature = temperature
        self.temperature_drop_per_iter = temperature_drop_per_iter
        self.fancy_opt = fancy_opt
        self.mu_shared = approx.groups[0].params_dict['mu']
        self.rho_shared = approx.groups[0].params_dict['rho']
        dim = self.mu_shared.get_value(borrow=True).size
        self.dim = dim

        # the flat indices to update; None updates everything
        self.indices = None
        if fancy_opt.sample_specific_only:
            indices = []
            for vmap in io_commons.get_var_map_list_from_mean_field_approx(approx):
                if vmap.var in model.sample_specific_var_registry:
                    indices += range(vmap.slc.start, vmap.slc.stop)
            self.indices = torch.tensor(indices, dtype=torch.int64, device=self.device)
        num_dof = dim if self.indices is None else len(self.indices)

        def zeros():
            return pytensor.shared(np.zeros((num_dof,), dtype=types.floatX), broadcastable=(False,))

        # in the order of the parameters: mu, rho
        fancy_opt.m_tensors = [zeros(), zeros()]
        fancy_opt.u_tensors = [zeros(), zeros()]
        if not fancy_opt.disable_bias_correction:
            fancy_opt.res_tensor = pytensor.shared(np.asarray(fancy_opt.beta1, dtype=types.floatX))

        # PyMC draws the seed of the step function from the approximation's generator. Taking the same draw keeps the
        # later draws (samplers) unchanged, and seeding NumPy as PyTensor does gives the same noise.
        seed = approx.rng.randint(2**30, dtype=np.int64)
        self.noise = np.random.Generator(np.random.PCG64(np.random.SeedSequence(int(seed)).spawn(1)[0]))

        block_size = int(os.environ.get('GCNV_BLOCK', '0'))
        self.log_joint = model.torch_log_joint(approx.ordering, self.device, block_size)
        _logger.info("ADVI gradient steps on PyTorch {0}, device {1}".format(torch.__version__, self.device))

    def _to_device(self, shared) -> torch.Tensor:
        return torch.tensor(shared.get_value(borrow=True), dtype=torch.float64, device=self.device)

    def pull(self):
        """Copies parameters, optimizer state and discrete posteriors to the device."""
        self.mu = self._to_device(self.mu_shared)
        self.rho = self._to_device(self.rho_shared)
        self.m = [self._to_device(t) for t in self.fancy_opt.m_tensors]
        self.u = [self._to_device(t) for t in self.fancy_opt.u_tensors]
        if not self.fancy_opt.disable_bias_correction:
            self.res = float(self.fancy_opt.res_tensor.get_value())
        self.log_joint.refresh()

    def push(self):
        """Copies parameters and optimizer state back to the shared tensors."""
        def store(shared, values):
            shared.set_value(values.cpu().numpy().astype(types.floatX, copy=True))

        store(self.mu_shared, self.mu)
        store(self.rho_shared, self.rho)
        for shared, values in zip(self.fancy_opt.m_tensors + self.fancy_opt.u_tensors, self.m + self.u):
            store(shared, values)
        if not self.fancy_opt.disable_bias_correction:
            self.fancy_opt.res_tensor.set_value(np.asarray(self.res, dtype=types.floatX))

    def __call__(self) -> float:
        """Takes one step and returns the noisy loss T * log q - log p."""
        eps = torch.from_numpy(self.noise.standard_normal(self.dim)).to(self.device)
        sigma = torch.nn.functional.softplus(self.rho)
        logq = torch.sum(-0.5 * eps ** 2 - _HALF_LN_2PI - torch.log(sigma))
        logp, grad = self.log_joint.value_and_grad(self.mu + sigma * eps)

        temperature = float(self.temperature.get_value()[0])
        slope = torch.sigmoid(self.rho)
        # gradients of T * log q - log p; log q does not depend on mu under reparametrization
        gradients = (-grad, -temperature * slope / sigma - grad * eps * slope)

        opt = self.fancy_opt
        if opt.disable_bias_correction:
            step_size = opt.learning_rate
        else:
            self.res *= opt.beta1
            step_size = opt.learning_rate / (1.0 - self.res)
        for k, (parameter, gradient) in enumerate(zip((self.mu, self.rho), gradients)):
            if self.indices is not None:
                gradient = gradient[self.indices]
            self.m[k] = opt.beta1 * self.m[k] + (1.0 - opt.beta1) * gradient
            self.u[k] = torch.maximum(opt.beta2 * self.u[k], torch.abs(gradient))
            step = step_size * self.m[k] / (self.u[k] + opt.epsilon)
            if self.indices is None:
                parameter -= step
            else:
                parameter[self.indices] -= step

        if self.temperature_drop_per_iter > 0:
            self.temperature.set_value(np.asarray(
                [max(1.0, temperature - self.temperature_drop_per_iter)], dtype=types.floatX))
        return float(temperature * logq - logp)
