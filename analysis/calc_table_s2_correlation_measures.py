"""Supplementary Table S2: correlation measures implied by the latent within-class correlation rho of the binormal model,
for the boundary pair of AUROCs (candidate 0.70, incumbent 0.75): within-class Spearman and Kendall correlations (closed
form), correlations of the DeLong placement values V10 and V01 (Monte Carlo, 400,000 draws, seed 1), and the pooled
(class-mixed) Pearson correlation of the two models' scores (closed form; Table S2 shows prevalence 0.25).

The code below this docstring is section (1) of the calculation script of the first revision, unchanged; its printed
output is the source of Table S2. Usage: python3 -I analysis/calc_table_s2_correlation_measures.py
"""
import numpy as np
from scipy import stats
N = stats.norm
print("=== (1) Generator: exact AUROC mapping and correlation measures ===")
for A in (0.65, 0.70, 0.75, 0.80, 0.85):
    mu = np.sqrt(2)*N.ppf(A)
    print(f"target AUROC {A}: class-mean gap mu={mu:.4f}; population AUROC Phi(mu/sqrt2)={N.cdf(mu/np.sqrt(2)):.6f}")
rng = np.random.default_rng(1)
def placement_corr(Ac, Ai, rho, n=400000):
    mc, mi = np.sqrt(2)*N.ppf(Ac), np.sqrt(2)*N.ppf(Ai)
    z = rng.standard_normal((n,2)); zc = z[:,0]; zi = rho*z[:,0]+np.sqrt(1-rho**2)*z[:,1]
    # positive-case placement value V10 = P(S_neg < s_pos) = Phi(Z + mu)
    v10c, v10i = N.cdf(zc+mc), N.cdf(zi+mi)
    # negative-case placement value V01 = P(S_pos > s_neg) = 1-Phi(Z - mu) = Phi(mu - Z)
    v01c, v01i = N.cdf(mc-zc), N.cdf(mi-zi)
    return np.corrcoef(v10c,v10i)[0,1], np.corrcoef(v01c,v01i)[0,1]
print("\nlatent rho -> within-class Spearman, Kendall, placement-value correlations (AUROC 0.75 vs 0.70, i.e. boundary)")
for rho in (0.3, 0.6, 0.8, 0.9, 0.95):
    sp = 6/np.pi*np.arcsin(rho/2); kt = 2/np.pi*np.arcsin(rho)
    p10, p01 = placement_corr(0.70, 0.75, rho)
    print(f"rho={rho}: Spearman={sp:.3f} Kendall={kt:.3f} corr(V10)={p10:.3f} corr(V01)={p01:.3f}")
print("\npooled (class-mixed) Pearson correlation of candidate/incumbent scores, prevalence pi, AUROC 0.70 vs 0.75")
mc, mi = np.sqrt(2)*N.ppf(0.70), np.sqrt(2)*N.ppf(0.75)
for rho in (0.3, 0.6, 0.8):
    for pi in (0.1, 0.25, 0.5):
        v = pi*(1-pi)
        r = (rho + v*mc*mi)/np.sqrt((1+v*mc**2)*(1+v*mi**2))
        print(f"  rho={rho} prevalence={pi}: pooled corr={r:.3f}")
# small numeric check of achieved AUROC with finite large sample
def emp_auc(A, npos=3000, nneg=3000):
    mu = np.sqrt(2)*N.ppf(A); p = rng.standard_normal(npos)+mu/2; q = rng.standard_normal(nneg)-mu/2
    r = stats.rankdata(np.r_[p,q]); return (r[:npos].sum()-npos*(npos+1)/2)/(npos*nneg)
print("\nnumeric check (one large sample each):", {A: round(emp_auc(A),4) for A in (0.70,0.75,0.85)})
