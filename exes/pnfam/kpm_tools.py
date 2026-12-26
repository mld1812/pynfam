#!/usr/bin/env python3
"""
Post-processing for pnFAM Chebyshev KPM moments (<fam_output_filename>.kpm).

Method: A. Bjelcic, T. Niksic, Z. Drmac, Comput. Phys. Commun. 280 (2022) 108477.

Conventions (same as pnFAM):
  S(z)  = F^+ [X(z); Y(z)],  with (H - z sigma_z)[X;Y] = -F
  pnFAM "Strength" column = -S/pi, so Im(Strength) = dB/dw (smeared).
  mu_n = 1/(1+delta_n0) F^+ T_n(sigma_z H / Omega_b) sigma_z F

Usage:
  kpm_tools.py info     FILE.kpm
  kpm_tools.py strength FILE.kpm --emin 0 --emax 20 --de 0.05 [--kernel lorentz --lam 1.5]
  kpm_tools.py compare  FILE.kpm FAM.out     # FAM.out = pynfam contour table (GT-K1.out etc.)
  kpm_tools.py selftest                      # checks the formulas on a synthetic QRPA matrix
"""
import argparse
import sys

import numpy as np


# ----------------------------------------------------------------------------
# Reading
# ----------------------------------------------------------------------------
def read_kpm(path):
    """Return (meta dict, mu array, {xterm label: mu array})."""
    meta = {}
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                if ' = ' in line and not line.startswith('# columns'):
                    key, val = line[1:].split(' = ', 1)
                    meta[key.strip()] = val.strip()
                continue
            if line.strip():
                rows.append([float(x) for x in line.split()])
    data = np.array(rows)
    mu = data[:, 1]
    labels = meta.get('xterms', '').split()
    xterms = {}
    for i, lab in enumerate(labels):
        col = data[:, 2 + i]
        xterms[lab] = col[~np.isnan(col)]
    for key in ('omega_b', 'e2qp_min', 'e2qp_max', 'lanczos_lambda_min',
                'lanczos_lambda_max', 'hermiticity_err', 'quench_residual_int'):
        if key in meta:
            meta[key] = float(meta[key])
    for key in ('n_matvec', 'max_moment', 'max_moment_xterm', 'k'):
        if key in meta:
            meta[key] = int(meta[key])
    return meta, mu, xterms


# ----------------------------------------------------------------------------
# Kernels (Weisse et al., RMP 78, 275 (2006); Bjelcic et al. Eqs. 52-54)
# ----------------------------------------------------------------------------
def kernel(name, nmom, lam=1.5):
    """Kernel coefficients g_n, n = 0..nmom-1."""
    n = np.arange(nmom)
    if name == 'dirichlet':
        return np.ones(nmom)
    if name == 'jackson':
        N = nmom
        q = np.pi / (N + 1)
        return ((N - n + 1) * np.cos(q * n) + np.sin(q * n) / np.tan(q)) / (N + 1)
    if name == 'lorentz':
        return np.sinh(lam * (1 - n / nmom)) / np.sinh(lam)
    raise ValueError('unknown kernel ' + name)


def kernel_width(name, nmom, omega_b, lam=1.5):
    """Approximate smearing (MeV): Lorentz half-width or Jackson Gaussian sigma."""
    if name == 'lorentz':
        return omega_b * lam / nmom
    if name == 'jackson':
        return omega_b * np.pi / nmom
    return float('nan')


# ----------------------------------------------------------------------------
# Evaluation
# ----------------------------------------------------------------------------
def green_sum(mu, omega_b, z, g=None):
    """S(z) = 2/(Omega_b s) sum_n g_n mu_n r^n  (z off the real axis).

    Without a kernel this is the exact FAM strength S(z), truncated after
    len(mu) moments; the truncation error decays like |r|^n.
    Returns (S, |r|).
    """
    z = np.atleast_1d(np.asarray(z, dtype=complex))
    coef = mu if g is None else mu * g
    zeta = z / omega_b
    sq = np.sqrt(zeta * zeta - 1)
    r = zeta - sq
    alt = zeta + sq
    r = np.where(np.abs(alt) < np.abs(r), alt, r)
    s = 0.5 * (1 / r - r)
    acc = np.polynomial.polynomial.polyval(r, coef)  # sum_n coef_n r^n
    return 2.0 / (omega_b * s) * acc, np.abs(r)


def density(mu, omega_b, w, g=None, chunk=2000):
    """dB/dw on real energies w (|w| < Omega_b): 2/(pi sqrt(Ob^2-w^2)) sum g_n mu_n T_n(w/Ob)."""
    w = np.atleast_1d(np.asarray(w, dtype=float))
    coef = mu if g is None else mu * g
    x = w / omega_b
    out = np.empty_like(x)
    for i in range(0, len(x), chunk):
        out[i:i + chunk] = np.polynomial.chebyshev.chebval(x[i:i + chunk], coef)
    return 2.0 / (np.pi * np.sqrt(omega_b**2 - w**2)) * out


def pnfam_strength(S):
    """pnFAM output convention: Strength = -S/pi (Im part = dB/dw)."""
    return -S / np.pi


# ----------------------------------------------------------------------------
# Commands
# ----------------------------------------------------------------------------
def cmd_info(args):
    meta, mu, xt = read_kpm(args.file)
    for k, v in meta.items():
        print(f'{k:22s} {v}')
    nm = len(mu)
    ob = meta['omega_b']
    print(f'{"moments":22s} {nm}')
    for kern, lam in (('lorentz', 1.5), ('lorentz', 4.0), ('jackson', None)):
        lab = kern if lam is None else f'{kern}(lambda={lam})'
        print(f'{"width " + lab:22s} {kernel_width(kern, nm, ob, lam or 1.5):.4f} MeV')
    print(f'{"sum rule 2*mu_0":22s} {2 * mu[0]:.10e}   (= sum of B(+) - B(-), i.e. m0 difference)')


def cmd_strength(args):
    meta, mu, xt = read_kpm(args.file)
    ob = meta['omega_b']
    g = kernel(args.kernel, len(mu), args.lam)
    w = np.arange(args.emin, args.emax + 0.5 * args.de, args.de)
    rho = density(mu, ob, w, g)
    width = kernel_width(args.kernel, len(mu), ob, args.lam)
    print(f'# KPM dB/dw  kernel={args.kernel} lam={args.lam}  approx width={width:.4f} MeV  omega_b={ob}')
    print('#   omega            dB/dw')
    for wi, ri in zip(w, rho):
        print(f'{wi:10.4f} {ri:20.10e}')


def read_fam_table(path):
    """pynfam contour table: idx Re(E) Im(E) Re(Str) Im(Str) Time Conv."""
    rows = []
    with open(path) as fh:
        for line in fh:
            p = line.split()
            if not p or line.lstrip().startswith('#'):
                continue
            try:
                rows.append([float(x) for x in p[1:5]])
            except ValueError:
                continue
    return np.array(rows)


def cmd_compare(args):
    meta, mu, xt = read_kpm(args.file)
    ob = meta['omega_b']
    fam = read_fam_table(args.fam)
    z = fam[:, 0] + 1j * fam[:, 1]
    S, rabs = green_sum(mu, ob, z)
    kpm = pnfam_strength(S)
    trunc = rabs ** len(mu)
    print(f'# omega_b = {ob},  moments = {len(mu)}')
    print('# trunc = |r|^n_moments: KPM value is converged only where trunc << 1')
    print(f'#{"Re(z)":>9s} {"Im(z)":>8s} {"FAM Re":>14s} {"KPM Re":>14s} {"FAM Im":>14s} {"KPM Im":>14s} {"rel.diff":>10s} {"trunc":>9s}')
    for zi, f, k, t in zip(z, fam[:, 2:4], kpm, trunc):
        fc = f[0] + 1j * f[1]
        rel = abs(k - fc) / max(abs(fc), 1e-300)
        print(f'{zi.real:10.4f} {zi.imag:8.4f} {f[0]:14.6e} {k.real:14.6e} {f[1]:14.6e} {k.imag:14.6e} {rel:10.2e} {t:9.1e}')


# ----------------------------------------------------------------------------
# Self test on a synthetic QRPA matrix (dense linear algebra)
# ----------------------------------------------------------------------------
def kpm_moments(H, F, omega_b, nit):
    """Exact replica of the Fortran recursion (Algorithm 1, doubling trick)."""
    n2 = len(F) // 2
    sz = np.ones(2 * n2); sz[n2:] = -1
    mu = np.zeros(2 * nit + 1)
    a_old = sz * F
    mu[0] = 0.5 * F @ a_old
    a_new = sz * (H @ a_old) / omega_b
    mu[1] = F @ a_new
    for n in range(1, nit + 1):
        mu[2 * n - 1] = 2 * a_old @ (sz * a_new) - mu[1]
        mu[2 * n] = 2 * a_new @ (sz * a_new) - 2 * mu[0]
        if n < nit:
            a_old, a_new = a_new, 2 * sz * (H @ a_new) / omega_b - a_old
    return mu


def cmd_selftest(args):
    rng = np.random.default_rng(1)
    n = 120
    E = np.sort(rng.uniform(2, 80, n))                    # unperturbed 2QP energies
    V = rng.normal(size=(n, n)); V = 0.5 * (V + V.T) * 0.15
    Bm = rng.normal(size=(n, n)); Bm = 0.5 * (Bm + Bm.T) * 0.10
    A = np.diag(E) + V
    H = np.block([[A, Bm], [Bm, A]])
    assert np.linalg.eigvalsh(H).min() > 0, 'synthetic H not positive definite'
    F = np.concatenate([rng.normal(size=n), 0.4 * rng.normal(size=n)])   # F20 != F02 (pn-like)
    sz = np.concatenate([np.ones(n), -np.ones(n)])

    omega_b = 1.05 * np.linalg.eigvalsh(H).max()
    Om = np.abs(np.linalg.eigvals(sz[:, None] * H)).max()
    print(f'Omega_max = {Om:.4f} <= lambda_max(H) = {omega_b / 1.05:.4f}: {Om <= omega_b / 1.05 + 1e-9}')

    nit = 600
    mu = kpm_moments(H, F, omega_b, nit)

    # Exact strength vs Green-function sum
    worst = 0
    for z in [5 + 2j, 20 + 3j, 40 + 1.5j, -10 + 2j, 60 + 5j]:
        sol = np.linalg.solve(H - z * np.diag(sz), -F)
        S_ex = F @ sol
        S_kpm, rabs = green_sum(mu, omega_b, z)
        rel = abs(S_kpm[0] - S_ex) / abs(S_ex)
        worst = max(worst, rel)
        print(f'z={z!s:>10s}  S_exact={S_ex:.8f}  S_kpm={S_kpm[0]:.8f}  rel={rel:.1e}  |r|^n={rabs[0]**len(mu):.1e}')

    # Moments vs eigen-decomposition: mu_0 = 1/2 F^+ sigma_z F, and spectral weights
    lam, W = np.linalg.eig(sz[:, None] * H)
    Winv = np.linalg.inv(W)
    wts = (F @ W) * (Winv @ (sz * F))
    x = lam.real / omega_b
    mu_eig = np.array([np.sum(wts * np.cos(k * np.arccos(np.clip(x, -1, 1)))).real for k in range(len(mu))])
    mu_eig[0] *= 0.5
    print(f'moments vs eigendecomposition: max |diff| = {np.abs(mu - mu_eig).max():.2e}  (|mu_0| = {abs(mu[0]):.3e})')

    ok = worst < 1e-8 and np.abs(mu - mu_eig).max() < 1e-8 * np.abs(mu).max()
    print('SELFTEST', 'PASSED' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('info'); p.add_argument('file')
    p = sub.add_parser('strength'); p.add_argument('file')
    p.add_argument('--emin', type=float, default=0.0)
    p.add_argument('--emax', type=float, default=20.0)
    p.add_argument('--de', type=float, default=0.05)
    p.add_argument('--kernel', default='lorentz', choices=['lorentz', 'jackson', 'dirichlet'])
    p.add_argument('--lam', type=float, default=1.5)
    p = sub.add_parser('compare'); p.add_argument('file'); p.add_argument('fam')
    sub.add_parser('selftest')
    args = ap.parse_args()
    return {'info': cmd_info, 'strength': cmd_strength,
            'compare': cmd_compare, 'selftest': cmd_selftest}[args.cmd](args) or 0


if __name__ == '__main__':
    sys.exit(main())
