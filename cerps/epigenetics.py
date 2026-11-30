"""Epigenetic state dynamics: continuous intracellular dynamics and
stochastic inheritance kernels at cell division.

u_i in [0, 1] is the fraction of activating epigenetic marks (methylated
CpG sites or modified nucleosomes) at the regulatory region of gene i.

1. Continuous dynamics (within the cell cycle), GRN -> epigenetics:

       du_i/dt = (w0 + w1 * act_i) * (1 - u_i)
                 - (e0 + e1 * (1 - act_i)) * u_i

   where act_i is the activation level of gene i.  Activity-dependent
   mark writing/erasing: active genes recruit chromatin writers that lay
   down activating marks, inactive genes lose them.  Precedents for the
   two directions of this coupling are Berry, Dean & Howard 2017 (Cell
   Systems 4:445 -- the erasure rate is proportional to the transcription
   rate f, Eq. 3) and Miyamoto, Furusawa & Kaneko 2015 (PLoS Comput Biol
   11:e1004476 -- a slow epigenetic variable relaxes toward a
   transcription-dependent target, tau_epi*dtheta/dt = (Theta - alpha*x)
   - theta).  NOTE: if u denotes a *repressive* mark (H3K27me3-like or
   DNA methylation) rather than an activating one, the sign of the
   coupling must be reversed -- the code does not know which mark u is.

2. Division kernels (epigenetic state of the two daughters given the
   mother's state v).  All kernels share the same conditional mean
   phi(v) so that switching kernels changes ONLY the noise, not the
   deterministic drift -- this is what makes cross-kernel comparisons
   controlled experiments:

   beta          - paper Eqs. (6)-(8): u ~ Beta(m0*phi, m0*(1-phi)),
                   phi(v) = m1 + m2*(m3 v)^m4/(1 + (m3 v)^m4)
   gaussian      - u ~ N(phi(v), sigma_g^2) truncated to [0, 1]
                   (proper truncated normal by rejection)
   cpg           - mechanistic semi-conservative inheritance over M
                   explicit sites.  ``cpg_mode="moment"`` (default) sets
                   the per-site marking probability to phi(v), so that
                   E[u]=phi(v) and Var[u]=phi(1-phi)/M -- with
                   M = m0+1 this matches the beta kernel exactly in both
                   moments.  ``cpg_mode="mechanistic"`` keeps the
                   classical maintain/de-novo rule
                   (p_maintain / p_denovo), whose mean map is the affine
                   function p_m*v + p_d*(1-v) and therefore has a
                   DIFFERENT fixed point (0.143 vs 0.132 for the default
                   parameters): use it only for mechanistic studies, not
                   for controlled comparisons against the other kernels.
   deterministic - u = phi(v)
"""
import numpy as np


def phi_map(v, cfg):
    """Conditional mean of the daughter's epigenetic state (Hill map)."""
    g = (cfg.m3 * v) ** cfg.m4
    return cfg.m1 + cfg.m2 * g / (1.0 + g)


def continuous_step(u, act, cfg, dt):
    """One explicit-Euler step of the continuous epigenetic dynamics."""
    w = cfg.w0 + cfg.w1 * act
    e = cfg.e0 + cfg.e1 * (1.0 - act)
    du = w * (1.0 - u) - e * u
    return np.clip(u + du * dt, 0.0, 1.0)


def inherit(mother_u, cfg, rng):
    """Draw daughter epigenetic states.

    mother_u : (n_divisions, G) mother states
    returns (daughter1, daughter2): two (n_divisions, G) arrays
    """
    v = mother_u
    if cfg.kernel == "deterministic":
        d1 = phi_map(v, cfg)
        d2 = d1.copy()
        return d1, d2
    if cfg.kernel == "beta":
        phi = phi_map(v, cfg)
        a = cfg.m0 * phi
        b = cfg.m0 * (1.0 - phi)
        rho = float(getattr(cfg, "sister_corr", 0.0) or 0.0)
        if rho <= 0.0:
            d1 = rng.beta(a, b)
            d2 = rng.beta(a, b)
        else:
            # Gaussian copula: latent correlation rho, exact Beta marginals
            # (u ~ U(0,1) marginally, so Beta.ppf(u) ~ Beta(a,b)).
            from scipy.stats import norm, beta as beta_dist
            rho = min(max(rho, 0.0), 0.999)
            sr, si = np.sqrt(rho), np.sqrt(1.0 - rho)
            zs = rng.standard_normal(v.shape)
            z1 = rng.standard_normal(v.shape)
            z2 = rng.standard_normal(v.shape)
            u1 = np.clip(norm.cdf(sr * zs + si * z1), 1e-12, 1 - 1e-12)
            u2 = np.clip(norm.cdf(sr * zs + si * z2), 1e-12, 1 - 1e-12)
            d1 = beta_dist.ppf(u1, a, b)
            d2 = beta_dist.ppf(u2, a, b)
        return d1, d2
    if cfg.kernel == "gaussian":
        if float(getattr(cfg, "sister_corr", 0.0) or 0.0) > 0.0:
            raise ValueError(
                "sister_corr is implemented for the beta and cpg kernels "
                "only; the truncated-normal kernel keeps independent sisters")
        phi = phi_map(v, cfg)
        d1 = _trunc_normal(phi, cfg.sigma_g, rng)
        d2 = _trunc_normal(phi, cfg.sigma_g, rng)
        return d1, d2
    if cfg.kernel == "cpg":
        M = cfg.cpg_sites
        mode = getattr(cfg, "cpg_mode", "moment")
        n, G = v.shape
        out = []
        if mode == "moment":
            # per-site marking probability = phi(v): matches the beta
            # kernel in mean AND (with M = m0+1) in variance
            q = np.clip(phi_map(v, cfg), 0.0, 1.0)
            rho = float(getattr(cfg, "sister_corr", 0.0) or 0.0)
            if rho <= 0.0:
                for d in range(2):
                    u_new = np.empty_like(v)
                    for g in range(G):
                        p = np.repeat(q[:, g:g + 1], M, axis=1)
                        u_new[:, g] = (rng.random((n, M)) < p).mean(axis=1)
                    out.append(u_new)
            else:
                # shared latent per gene/site -> correlated sister uniforms
                from scipy.stats import norm
                rho = min(max(rho, 0.0), 0.999)
                sr, si = np.sqrt(rho), np.sqrt(1.0 - rho)
                shares = [rng.standard_normal((n, M)) for _ in range(G)]
                for d in range(2):
                    u_new = np.empty_like(v)
                    for g in range(G):
                        z = rng.standard_normal((n, M))
                        u = norm.cdf(sr * shares[g] + si * z)
                        p = np.repeat(q[:, g:g + 1], M, axis=1)
                        u_new[:, g] = (u < p).mean(axis=1)
                    out.append(u_new)
            return out[0], out[1]
        # mechanistic mode: semi-conservative maintenance / de-novo
        for d in range(2):
            u_new = np.empty_like(v)
            for g in range(G):
                marked = rng.random((n, M)) < v[:, g:g + 1]
                keep = rng.random((n, M)) < cfg.cpg_p_maintain
                gain = rng.random((n, M)) < cfg.cpg_p_denovo
                daughter_marked = np.where(marked, keep, gain)
                u_new[:, g] = daughter_marked.mean(axis=1)
            out.append(u_new)
        return out[0], out[1]
    raise ValueError(f"unknown kernel {cfg.kernel!r}")


def _trunc_normal(target, sd, rng, a=0.0, b=1.0):
    """Truncated normal on [a, b] whose mean is exactly ``target``.

    Truncating a normal necessarily shifts its mean: for phi = 0.081 and
    sd = 0.30 about 39% of the mass lies below 0, and the conditional
    mean of the truncated law is 0.270, not 0.081.  Neither clipping nor
    folding restores the mean (folding gives 0.248, rejection gives
    0.270 -- both wrong).  The kernel instead solves for the
    pre-truncation mean mu* such that E[N(mu*, sd) | a <= X <= b] equals
    the requested target, then draws *exactly* from that truncated normal
    by inversion of its CDF.

    The inversion path is essential in the tails.  The previous
    rejection implementation bracketed mu* at ``a - 12 sd``.  For a
    target far below the mode (e.g. phi = 0.02, sd = 0.3) the truncated
    mean at that lower bracket is already above the target, so the
    bisection never brackets the root; rejection then exhausts its
    budget and overwrites every pending draw with the target, collapsing
    the variance to zero.  ``scipy.stats.truncnorm`` evaluates the
    Mills ratio and the inverse CDF in log space and remains accurate
    for standardised bounds of order 100, so both the solve and the draw
    are stable here.
    """
    target = np.asarray(target, float)
    shape = target.shape
    t = np.clip(target.ravel(), a, b)
    if sd <= 0:
        return t.reshape(shape)

    # Far-from-both-bounds elements are untruncated to machine precision;
    # keeping mu = target there avoids an unnecessary root solve.
    far = (t - a > 8.0 * sd) & (b - t > 8.0 * sd)
    mu = t.copy()
    need = ~far
    if need.any():
        tn = t[need]
        # Many cells share the same phi (same gene, same mother state), so
        # solve once per distinct target rather than once per cell.
        uniq, inv = np.unique(tn, return_inverse=True)
        # A 100-sigma bracket always contains the root: at mu = a - 100 sd
        # the truncated mean is a + O(sd/100), below any target > a.
        lo = np.full(uniq.shape, a - 100.0 * sd)
        hi = np.full(uniq.shape, b + 100.0 * sd)
        m = uniq.copy()
        for _ in range(35):
            tm = _trunc_mean(m, sd, a, b)
            too_low = tm < uniq
            lo = np.where(too_low, m, lo)
            hi = np.where(too_low, hi, m)
            m = np.where(too_low, 0.5 * (m + hi), 0.5 * (m + lo))
            if np.max(hi - lo) < 1e-9 * max(sd, 1e-12):
                break
        mu[need] = m[inv]

    from scipy.stats import truncnorm
    al = (a - mu) / sd
    bl = (b - mu) / sd
    val = truncnorm.rvs(al, bl, loc=mu, scale=sd, size=t.shape,
                        random_state=rng)
    val = np.asarray(val, float).reshape(shape)
    # exact endpoints are degenerate; preserve them without a root solve
    val = np.where(target <= a, a, val)
    val = np.where(target >= b, b, val)
    return np.clip(val, a, b)


def _trunc_mean(mu, sd, a=0.0, b=1.0):
    """E[N(mu, sd) | a <= X <= b] (vectorised, stable in both tails)."""
    from scipy.stats import truncnorm
    al = (a - np.asarray(mu, float)) / sd
    bl = (b - np.asarray(mu, float)) / sd
    return truncnorm.mean(al, bl, loc=mu, scale=sd)
