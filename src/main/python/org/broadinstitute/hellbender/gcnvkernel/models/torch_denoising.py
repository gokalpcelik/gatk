"""PyTorch form of the log joint of `DenoisingModel`, with its gradient, and of its log copy number emission, for CPU
or GPU.


The density is the one PyMC builds from `DenoisingModel`, in the same unconstrained coordinates (`psi_t_log__`,
`ard_u_interval__`, ...) and in the flat parameter order of the mean-field approximation. The gradient step and the
log emission sampler use this; the copy ratio sampling and the caller still use PyTensor.
"""
import math

import numpy as np
import torch

from . import commons

_HALF_LN_2PI = 0.5 * math.log(2.0 * math.pi)


class TorchDenoisingLogJoint:
    """log p(continuous variables, n_st), with the discrete posteriors taken from the shared workspace."""

    def __init__(self, model_config, workspace, ard_upper_bound: float, ordering, device: torch.device,
                 block_size: int = 0, emission_only: bool = False):
        """Initializer.

        Args:
            model_config: an instance of `DenoisingModelConfig`
            workspace: an instance of `DenoisingCallingWorkspace`
            ard_upper_bound: upper bound of the uniform prior of the ARD precisions
            ordering: `approx.ordering` of the mean-field approximation
            device: where to compute
            block_size: intervals per block; 0 computes all intervals at once. Smaller blocks use less memory.
            emission_only: only `log_emission` will be used, so the copy number posteriors are not loaded
        """
        self.config = model_config
        self.workspace = workspace
        self.ard_upper_bound = ard_upper_bound
        self.device = device
        self.num_samples = workspace.num_samples
        self.num_intervals = workspace.num_intervals
        self.block_size = block_size if block_size > 0 else self.num_intervals

        self.slices = {name: entry[1] for name, entry in ordering.items()}
        expected = {'psi_t_log__', 'psi_s_log__', 'log_mean_bias_t', 'read_depth_s_log__'}
        if model_config.enable_bias_factors:
            expected |= {'ard_u_interval__', 'W_tu', 'z_su'}
        if model_config.enable_explicit_gc_bias_modeling:
            expected |= {'z_sg'}
        assert set(self.slices) == expected, \
            "Unexpected model variables: {0}; expected {1}".format(sorted(self.slices), sorted(expected))

        # data that does not change during inference
        self.n_st = self._tensor(workspace.n_st.get_value(borrow=True))
        self.ln_factorial_st = torch.lgamma(self.n_st + 1.0)
        self.average_ploidy_s = self._tensor(workspace.average_ploidy_s.get_value(borrow=True))
        self.read_depth_mu_s = self._tensor(
            np.log(workspace.global_read_depth_s) - 0.5 / model_config.depth_correction_tau)
        self.copy_number_values_c = self._tensor(workspace.copy_number_values_c.get_value(borrow=True))
        if model_config.enable_explicit_gc_bias_modeling:
            num_bins = model_config.num_gc_bins
            bins = [min(int(interval.get_annotation('GC_CONTENT') * num_bins), num_bins - 1)
                    for interval in workspace.interval_list]
            self.gc_bin_t = torch.tensor(bins, dtype=torch.int64, device=device)

        if not emission_only:
            self.refresh()

    def _tensor(self, values: np.ndarray) -> torch.Tensor:
        return torch.tensor(np.asarray(values, dtype=np.float64), dtype=torch.float64, device=self.device)

    def refresh(self):
        """Reads the discrete posteriors again. To be called whenever the caller may have changed them."""
        mode = self.config.q_c_expectation_mode
        workspace = self.workspace
        self.log_q_c_stc = self._tensor(workspace.log_q_c_stc.get_value(borrow=True))
        self.q_c_stc = torch.exp(self.log_q_c_stc)
        self.c_map_st = self._tensor(workspace.c_map_st.get_value(borrow=True))
        self._refresh_class_probabilities()

        # intervals of each block that need all copy number states, and those that use the MAP state
        if mode == 'hybrid':
            active = np.asarray(workspace.active_class_bitmask_t.get_value(borrow=True), dtype=bool)
        else:
            active = np.full((self.num_intervals,), mode != 'map')
        self.blocks = []
        for start in range(0, self.num_intervals, self.block_size):
            block = active[start:start + self.block_size]
            self.blocks.append((start, len(block),
                                torch.tensor(np.flatnonzero(block), dtype=torch.int64, device=self.device),
                                torch.tensor(np.flatnonzero(~block), dtype=torch.int64, device=self.device)))

    def _refresh_class_probabilities(self):
        if self.config.enable_bias_factors and self.config.disable_bias_factors_in_active_class:
            log_q_tau_tk = self.workspace.log_q_tau_tk.get_value(borrow=True)
            self.prob_silent_t = torch.exp(self._tensor(log_q_tau_tk[:, 0]))

    @staticmethod
    def _negative_binomial_logp(mu, alpha, value, ln_factorial):
        total = mu + alpha
        return (torch.lgamma(value + alpha) - ln_factorial - torch.lgamma(alpha)
                + torch.xlogy(value, mu / total) + torch.xlogy(alpha, alpha / total))

    def _part(self, theta: torch.Tensor, name: str, shape=None) -> torch.Tensor:
        values = theta[self.slices[name]]
        return values if shape is None else values.reshape(shape)

    def value_and_grad(self, theta: torch.Tensor):
        """Returns log p at the flat parameter vector `theta`, as a scalar tensor, and its gradient."""
        theta = theta.detach().requires_grad_(True)
        logp = self._priors(theta)
        logp.backward()
        total = logp.detach()
        for block in self.blocks:
            logp = self._block(theta, *block)
            logp.backward()
            total = total + logp.detach()
        return total, theta.grad

    def _priors(self, theta: torch.Tensor) -> torch.Tensor:
        """The terms that do not belong to a block of intervals: the priors of the sample-specific variables and of the
        ARD precisions."""
        config = self.config
        rate = 1.0 / config.psi_s_scale
        psi_s_log = self._part(theta, 'psi_s_log__')
        logp = torch.sum(math.log(rate) - rate * torch.exp(psi_s_log) + psi_s_log)

        # lognormal prior of the read depth; the Jacobian of the log transform cancels the 1 / depth factor
        tau = config.depth_correction_tau
        depth_log = self._part(theta, 'read_depth_s_log__')
        logp = logp + torch.sum(-0.5 * tau * (depth_log - self.read_depth_mu_s) ** 2
                                + 0.5 * math.log(tau) - _HALF_LN_2PI)

        if config.enable_bias_factors:
            # uniform prior with its interval transform
            ard_interval = self._part(theta, 'ard_u_interval__')
            logp = logp - torch.sum(torch.nn.functional.softplus(-ard_interval)
                                    + torch.nn.functional.softplus(ard_interval))
            z_su = self._part(theta, 'z_su')
            logp = logp + torch.sum(-0.5 * z_su ** 2 - _HALF_LN_2PI)

        if config.enable_explicit_gc_bias_modeling:
            sd = config.gc_curve_sd
            z_sg = self._part(theta, 'z_sg')
            logp = logp + torch.sum(-0.5 * (z_sg / sd) ** 2 - math.log(sd) - _HALF_LN_2PI)
        return logp

    def _block(self, theta: torch.Tensor, start: int, length: int, exact_t: torch.Tensor,
               map_t: torch.Tensor) -> torch.Tensor:
        """Emission terms and interval-specific priors of the intervals [start, start + length)."""
        config = self.config
        num_samples = self.num_samples
        stop = start + length
        eps_mapping = config.mapping_error_rate

        psi_t_log = self._part(theta, 'psi_t_log__')[start:stop]
        psi_t = torch.exp(psi_t_log)
        psi_s = torch.exp(self._part(theta, 'psi_s_log__'))
        log_mean_bias_t = self._part(theta, 'log_mean_bias_t')[start:stop]
        read_depth_s = torch.exp(self._part(theta, 'read_depth_s_log__'))

        rate = 1.0 / config.psi_t_scale
        logp = torch.sum(math.log(rate) - rate * psi_t + psi_t_log)
        sd = config.log_mean_bias_std
        logp = logp + torch.sum(-0.5 * (log_mean_bias_t / sd) ** 2 - math.log(sd) - _HALF_LN_2PI)

        if config.enable_bias_factors:
            ard_u = self.ard_upper_bound * torch.sigmoid(self._part(theta, 'ard_u_interval__'))
            w_tu = self._part(theta, 'W_tu', (self.num_intervals, config.max_bias_factors))[start:stop]
            logp = logp + length * torch.sum(0.5 * torch.log(ard_u) - _HALF_LN_2PI) - 0.5 * torch.sum(ard_u * w_tu ** 2)

        bias_st, alpha_st = self._bias_and_alpha(theta, start, length)
        scale_s = (1.0 - eps_mapping) * read_depth_s
        error_s = eps_mapping * read_depth_s * self.average_ploidy_s

        n_st = self.n_st[:, start:stop]
        ln_factorial_st = self.ln_factorial_st[:, start:stop]

        if len(map_t) > 0:
            mu_st = (scale_s[:, None] * bias_st.index_select(1, map_t)
                     * self.c_map_st[:, start:stop].index_select(1, map_t) + error_s[:, None])
            logp = logp + torch.sum(self._negative_binomial_logp(
                mu_st, alpha_st.index_select(1, map_t), n_st.index_select(1, map_t),
                ln_factorial_st.index_select(1, map_t)))

        if len(exact_t) > 0:
            mu_stc = (scale_s[:, None, None] * bias_st.index_select(1, exact_t)[:, :, None]
                      * self.copy_number_values_c[None, None, :] + error_s[:, None, None])
            logp_stc = self._negative_binomial_logp(
                mu_stc, alpha_st.index_select(1, exact_t)[:, :, None], n_st.index_select(1, exact_t)[:, :, None],
                ln_factorial_st.index_select(1, exact_t)[:, :, None])
            log_q_c_stc = self.log_q_c_stc[:, start:stop].index_select(1, exact_t)
            if config.q_c_expectation_mode == 'marginalize':
                logp = logp + torch.sum(torch.logsumexp(log_q_c_stc + logp_stc, dim=2))
            else:
                q_c_stc = self.q_c_stc[:, start:stop].index_select(1, exact_t)
                logp = logp + torch.sum(q_c_stc * (logp_stc - log_q_c_stc))
        return logp

    def _bias_and_alpha(self, theta: torch.Tensor, start: int, length: int):
        """Multiplicative bias and negative binomial over-dispersion of the intervals [start, start + length)."""
        config = self.config
        num_samples = self.num_samples
        stop = start + length
        psi_t = torch.exp(self._part(theta, 'psi_t_log__')[start:stop])
        psi_s = torch.exp(self._part(theta, 'psi_s_log__'))

        log_bias_st = self._part(theta, 'log_mean_bias_t')[start:stop].expand(num_samples, length)
        if config.enable_bias_factors:
            num_factors = config.max_bias_factors
            w_tu = self._part(theta, 'W_tu', (self.num_intervals, num_factors))[start:stop]
            z_su = self._part(theta, 'z_su', (num_samples, num_factors))
            factors_st = z_su @ w_tu.T
            if config.disable_bias_factors_in_active_class:
                factors_st = self.prob_silent_t[start:stop] * factors_st
            log_bias_st = log_bias_st + factors_st
        if config.enable_explicit_gc_bias_modeling:
            z_sg = self._part(theta, 'z_sg', (num_samples, config.num_gc_bins))
            log_bias_st = log_bias_st + z_sg.index_select(1, self.gc_bin_t[start:stop])

        alpha_st = torch.clamp(torch.reciprocal(torch.exp(psi_t[None, :] + psi_s[:, None]) - 1.0), min=commons.eps)
        return torch.exp(log_bias_st), alpha_st

    def log_emission(self, thetas) -> torch.Tensor:
        """Mean over posterior samples of log p(n_st | copy number c), shape (samples, intervals, states).

        Args:
            thetas: flat parameter vectors, one per posterior sample; any iterable
        """
        self._refresh_class_probabilities()
        config = self.config
        eps_mapping = config.mapping_error_rate
        total_stc = torch.zeros((self.num_samples, self.num_intervals, len(self.copy_number_values_c)),
                                dtype=torch.float64, device=self.device)
        count = 0
        for theta in thetas:
            read_depth_s = torch.exp(self._part(theta, 'read_depth_s_log__'))
            scale_s = (1.0 - eps_mapping) * read_depth_s
            error_s = eps_mapping * read_depth_s * self.average_ploidy_s
            for start in range(0, self.num_intervals, self.block_size):
                length = min(self.block_size, self.num_intervals - start)
                bias_st, alpha_st = self._bias_and_alpha(theta, start, length)
                mu_stc = ((scale_s[:, None] * bias_st)[:, :, None] * self.copy_number_values_c[None, None, :]
                          + error_s[:, None, None])
                total_stc[:, start:start + length] += self._negative_binomial_logp(
                    mu_stc, alpha_st[:, :, None], self.n_st[:, start:start + length, None],
                    self.ln_factorial_st[:, start:start + length, None])
            count += 1
        return total_stc / count
