"""The copy number and interval class caller (`HHMMClassAndCopyNumberBasicCaller.call`) on PyTorch.

The chains are long (hundreds of thousands of intervals), so instead of stepping through them one interval at a time the
forward-backward algorithm cuts each chain into blocks of about sqrt(length) intervals and works on all blocks of all
samples of a batch side by side. In exact arithmetic the result is that of the sequential recursion.

The posteriors stay in the PyTensor shared variables of the workspace, as with the PyTensor caller.
GCNV_HMM_SAMPLES sets how many samples are processed at once (default 16); fewer use less GPU memory.
"""
import logging
import math
import os

import numpy as np
import torch

from .. import types
from .torch_advi import get_device

_logger = logging.getLogger(__name__)


def _log_matmul(a: torch.Tensor, b: torch.Tensor) -> torch.Tensor:
    """log(exp(a) exp(b)) for batches of matrices."""
    return torch.logsumexp(a[..., :, :, None] + b[..., None, :, :], dim=-2)


def _log_vecmat(v: torch.Tensor, m: torch.Tensor) -> torch.Tensor:
    return torch.logsumexp(v[..., :, None] + m, dim=-2)


def _log_matvec(m: torch.Tensor, v: torch.Tensor) -> torch.Tensor:
    return torch.logsumexp(m + v[..., None, :], dim=-1)


def forward_backward(log_prior_sc: torch.Tensor, log_trans_stcc: torch.Tensor, log_emission_stc: torch.Tensor):
    """Forward-backward algorithm on a batch of chains.

    Args:
        log_prior_sc: prior of the first position, shape (chains, states)
        log_trans_stcc: transitions, shape (chains, length - 1, states, states), indexed [departure, destination]
        log_emission_stc: emissions, shape (chains, length, states)

    Returns:
        log posterior (chains, length, states) and log data likelihood (chains,)
    """
    num_chains, length, num_states = log_emission_stc.shape
    num_steps = length - 1
    block = max(1, math.isqrt(num_steps))
    num_blocks = (num_steps + block - 1) // block

    # step matrices M_t[a, b] = transition(a -> b) + emission_t(b), padded with identities to whole blocks
    identity = torch.full((num_states, num_states), -math.inf, dtype=log_emission_stc.dtype,
                          device=log_emission_stc.device)
    identity.fill_diagonal_(0.0)
    steps = identity.repeat(num_chains, num_blocks * block, 1, 1)
    steps[:, :num_steps] = log_trans_stcc + log_emission_stc[:, 1:, None, :]
    steps = steps.reshape(num_chains, num_blocks, block, num_states, num_states)

    # product of the step matrices of every block
    products = steps[:, :, 0]
    for i in range(1, block):
        products = _log_matmul(products, steps[:, :, i])

    # forward and backward vectors at the block boundaries
    first_alpha = log_prior_sc + log_emission_stc[:, 0]
    alpha_start = [first_alpha]
    for k in range(num_blocks - 1):
        alpha_start.append(_log_vecmat(alpha_start[-1], products[:, k]))
    beta_end = [torch.zeros_like(first_alpha)]
    for k in range(num_blocks - 1, 0, -1):
        beta_end.append(_log_matvec(products[:, k], beta_end[-1]))
    beta_end.reverse()

    # inside the blocks
    alpha = torch.empty((num_chains, num_blocks, block, num_states), dtype=log_emission_stc.dtype,
                        device=log_emission_stc.device)
    current = torch.stack(alpha_start, dim=1)
    for i in range(block):
        current = _log_vecmat(current, steps[:, :, i])
        alpha[:, :, i] = current
    beta = torch.empty_like(alpha)
    current = torch.stack(beta_end, dim=1)
    for i in range(block - 1, -1, -1):
        beta[:, :, i] = current
        current = _log_matvec(steps[:, :, i], current)

    # positions 0 .. length - 1; `current` of the first block is now beta at position 0
    alpha_stc = torch.cat((first_alpha[:, None], alpha.reshape(num_chains, -1, num_states)[:, :num_steps]), dim=1)
    beta_stc = torch.cat((current[:, :1], beta.reshape(num_chains, -1, num_states)[:, :num_steps]), dim=1)
    log_posterior_stc = alpha_stc + beta_stc
    log_likelihood_st = torch.logsumexp(log_posterior_stc, dim=2)
    return log_posterior_stc - log_likelihood_st[:, :, None], log_likelihood_st[:, -1]


def _thermalize(log_prior_sc, log_trans_stcc, log_emission_stc, temperature: float):
    inverse = 1.0 / temperature
    log_prior_sc = inverse * log_prior_sc
    log_prior_sc = log_prior_sc - torch.logsumexp(log_prior_sc, dim=-1, keepdim=True)
    log_trans_stcc = inverse * log_trans_stcc
    log_trans_stcc = log_trans_stcc - torch.logsumexp(log_trans_stcc, dim=-1, keepdim=True)
    return log_prior_sc, log_trans_stcc, inverse * log_emission_stc


def _admix(new_log_p, previous_log_p, rate: float):
    """The new posterior admixed with the previous one, and the Jensen-Shannon distance between the result and it."""
    admixed = torch.logaddexp(new_log_p + float(np.log(rate)), previous_log_p + float(np.log(1.0 - rate)))
    log_difference = admixed - previous_log_p
    log_difference = torch.where(torch.isnan(log_difference), torch.zeros_like(log_difference), log_difference)
    distance = 0.5 * torch.sum((torch.exp(admixed) - torch.exp(previous_log_p)) * log_difference, dim=-1)
    return admixed, distance


class TorchHHMMCaller:
    """PyTorch form of `HHMMClassAndCopyNumberBasicCaller.call`."""

    def __init__(self, caller):
        """Initializer.

        Args:
            caller: the `HHMMClassAndCopyNumberBasicCaller` this works for
        """
        self.caller = caller
        self.device = get_device()
        self.batch = int(os.environ.get('GCNV_HMM_SAMPLES', '16'))
        assert self.batch > 0, "GCNV_HMM_SAMPLES must be positive"
        workspace = caller.shared_workspace
        self.num_samples = workspace.num_samples
        self.num_intervals = workspace.num_intervals

        baseline_sj = np.asarray(workspace.baseline_copy_number_sj, dtype=np.int64)
        t_to_j_t = np.asarray(workspace.t_to_j_map.get_value(borrow=True), dtype=np.int64)
        pi_sjkc = caller.pi_sjkc.get_value(borrow=True)
        # the priors depend on the sample and contig only through the baseline copy number
        baselines, first_of = np.unique(baseline_sj, return_index=True)
        pi_bkc = pi_sjkc.reshape((-1,) + pi_sjkc.shape[2:])[first_of]
        self.pi_bkc = self._tensor(pi_bkc)
        self.baseline_st = torch.tensor(np.searchsorted(baselines, baseline_sj)[:, t_to_j_t],
                                        dtype=torch.int64, device=self.device)
        self.cnv_stay_t = self._tensor(workspace.cnv_stay_prob_t.get_value(borrow=True))
        _logger.info("HMM calling on PyTorch {0}, device {1}".format(torch.__version__, self.device))

    def _tensor(self, values) -> torch.Tensor:
        return torch.tensor(np.asarray(values, dtype=np.float64), dtype=torch.float64, device=self.device)

    def _log_transition_parts(self):
        """log of (1 - stay) pi and of (1 - stay) pi + stay, shape (intervals - 1, baselines, classes, states): the
        transitions to another state and to the same state."""
        moved = (1.0 - self.cnv_stay_t)[:, None, None, None] * self.pi_bkc[None]
        return torch.log(moved), torch.log(moved + self.cnv_stay_t[:, None, None, None])

    def call(self, copy_number_reducer, class_reducer):
        """Updates q(c) and, unless disabled, q(tau); returns what `HHMMClassAndCopyNumberBasicCaller.call` does."""
        caller = self.caller
        workspace = caller.shared_workspace
        temperature = float(caller.temperature.get_value()[0])
        rate = caller.inference_params.caller_internal_admixing_rate

        log_off_tbkc, log_same_tbkc = self._log_transition_parts()
        log_q_c_stc, update_s, likelihood_s = self._update_copy_numbers(
            log_off_tbkc, log_same_tbkc, temperature, rate, copy_number_reducer)
        workspace.log_q_c_stc.set_value(log_q_c_stc, borrow=True)
        if caller.disable_class_update:
            return update_s, likelihood_s, None, None

        log_class_emission_tk = self._log_class_emission(log_off_tbkc, log_same_tbkc)
        workspace.log_class_emission_tk.set_value(log_class_emission_tk.cpu().numpy().astype(types.floatX),
                                                  borrow=True)
        class_update, class_likelihood = self._update_classes(
            log_class_emission_tk, temperature, rate, class_reducer)
        return update_s, likelihood_s, class_update, class_likelihood

    def _update_copy_numbers(self, log_off_tbkc, log_same_tbkc, temperature, rate, reducer):
        workspace = self.caller.shared_workspace
        previous_stc = workspace.log_q_c_stc.get_value(borrow=True)
        emission_stc = workspace.log_copy_number_emission_stc.get_value(borrow=True)
        q_tau_tk = torch.exp(self._tensor(workspace.log_q_tau_tk.get_value(borrow=True)))

        # transitions averaged over the interval classes; they depend on the sample only through the baseline
        log_off_tbc = torch.sum(q_tau_tk[1:, None, :, None] * log_off_tbkc, dim=2)
        log_same_tbc = torch.sum(q_tau_tk[1:, None, :, None] * log_same_tbkc, dim=2)
        log_prior_bc = torch.sum(q_tau_tk[0][None, :, None] * torch.log(self.pi_bkc), dim=1)
        log_prior_bc = log_prior_bc - torch.logsumexp(log_prior_bc, dim=1, keepdim=True)

        num_states = self.pi_bkc.shape[-1]
        same = torch.eye(num_states, dtype=torch.bool, device=self.device)
        time = torch.arange(self.num_intervals - 1, device=self.device)[None, :]
        new_stc = np.empty_like(previous_stc)
        update_s = np.zeros((self.num_samples,), dtype=types.floatX)
        likelihood_s = np.zeros((self.num_samples,), dtype=types.floatX)
        for start in range(0, self.num_samples, self.batch):
            stop = min(start + self.batch, self.num_samples)
            to_st = self.baseline_st[start:stop, 1:]  # baseline at the destination interval
            off_stc = log_off_tbc[time, to_st]
            trans = torch.where(same, log_same_tbc[time, to_st][..., None, :], off_stc[..., None, :])
            trans = trans - torch.logsumexp(trans, dim=-1, keepdim=True)
            prior = log_prior_bc[self.baseline_st[start:stop, 0]]
            prior, trans, emission = _thermalize(prior, trans, self._tensor(emission_stc[start:stop]), temperature)
            posterior, likelihood = forward_backward(prior, trans, emission)
            admixed, distance = _admix(posterior, self._tensor(previous_stc[start:stop]), rate)
            new_stc[start:stop] = admixed.cpu().numpy()
            likelihood_s[start:stop] = likelihood.cpu().numpy()
            for i, distance_t in enumerate(distance.cpu().numpy()):
                update_s[start + i] = reducer(distance_t)
        return new_stc, update_s, likelihood_s

    def _log_class_emission(self, log_off_tbkc, log_same_tbkc) -> torch.Tensor:
        """log emission of the interval classes, shape (intervals, classes), from the copy number posteriors. The
        posteriors of neighbouring intervals are taken as independent."""
        log_q_c_stc = self.caller.shared_workspace.log_q_c_stc.get_value(borrow=True)
        time = torch.arange(self.num_intervals - 1, device=self.device)[None, :]
        num_classes = self.pi_bkc.shape[1]
        total_tk = torch.zeros((self.num_intervals, num_classes), dtype=torch.float64, device=self.device)
        for start in range(0, self.num_samples, self.batch):
            stop = min(start + self.batch, self.num_samples)
            q_stc = torch.exp(self._tensor(log_q_c_stc[start:stop]))
            baseline_st = self.baseline_st[start:stop]
            total_tk[0] += torch.sum(torch.log(self.pi_bkc)[baseline_st[:, 0]] * q_stc[:, 0, None, :], dim=(0, 2))

            before, after = q_stc[:, :-1], q_stc[:, 1:]
            mass_st = torch.sum(before, dim=2)
            for k in range(num_classes):
                off = log_off_tbkc[time, baseline_st[:, 1:], k]
                same = log_same_tbkc[time, baseline_st[:, 1:], k]
                # sum over (a, b) of q(a) q(b) log T(a, b), where T has `off` in column b except for `same` at a = b
                value = torch.sum(after * off, dim=2) * mass_st + torch.sum(after * before * (same - off), dim=2)
                total_tk[1:, k] += torch.sum(value, dim=0)
        return total_tk

    def _update_classes(self, log_class_emission_tk, temperature, rate, reducer):
        workspace = self.caller.shared_workspace
        log_prior_k = self._tensor(workspace.log_prior_k)
        log_trans_tkk = self._tensor(workspace.log_trans_tkk)
        previous_tk = self._tensor(workspace.log_q_tau_tk.get_value(borrow=True))
        prior, trans, emission = _thermalize(
            log_prior_k[None], log_trans_tkk[None], log_class_emission_tk[None], temperature)
        posterior, likelihood = forward_backward(prior, trans, emission)
        admixed, distance = _admix(posterior[0], previous_tk, rate)
        workspace.log_q_tau_tk.set_value(admixed.cpu().numpy().astype(types.floatX), borrow=True)
        return reducer(distance.cpu().numpy()), float(likelihood[0])
