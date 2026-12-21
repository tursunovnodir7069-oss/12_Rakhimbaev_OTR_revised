"""Paper 12: statistics of the 6 x 7 dump-point temperature matrices (Fig. 2 values)."""
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

import os
_df = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "dump_point_temperatures.csv"))
_order = ["Front L", "Front R", "Rear L in", "Rear L out", "Rear R in", "Rear R out"]
def _mat(system):
    t = _df[_df.system == system].pivot(index="position", columns="cycle", values="temperature_C")
    return t.loc[_order].to_numpy(float)
KODA, TMS = _mat("KODA"), _mat("TMS")
pos = ["FL","FR","RLin","RLout","RRin","RRout"]

def anova2(M):
    r, c = M.shape; g = M.mean(); a = M.mean(1)-g; b = M.mean(0)-g
    SSa = c*(a**2).sum(); SSb = r*(b**2).sum(); SST = ((M-g)**2).sum(); SSe = SST-SSa-SSb
    dfa, dfb, dfe = r-1, c-1, (r-1)*(c-1)
    Fa = SSa/dfa/(SSe/dfe); Fb = SSb/dfb/(SSe/dfe)
    return dict(mean=M.mean(), sd=M.std(ddof=1), Fa=Fa, pa=stats.f.sf(Fa, dfa, dfe), Fb=Fb, pb=stats.f.sf(Fb, dfb, dfe),
                eta_a=SSa/SST, eta_b=SSb/SST, eta_e=SSe/SST, peta_a=SSa/(SSa+SSe), peta_b=SSb/(SSb+SSe))
for nm, M in (("KODA", KODA), ("TMS", TMS)):
    r = anova2(M); print(nm, {k: (round(v, 4) if v > 1e-3 else f"{v:.2e}") for k, v in r.items()})
    print("   front/rear", M[:2].mean().round(1), M[2:].mean().round(1), " range", M.min(), M.max())
    cm = M.mean(0); sl = stats.linregress(np.arange(1, 8), cm)
    print("   cycle means", cm.round(2), "slope", round(sl.slope, 3), "+-", round(sl.stderr, 3), "R2", round(sl.rvalue**2, 3), "p", f"{sl.pvalue:.2g}")
    X = np.column_stack([np.ones(7), np.arange(1, 8), np.arange(1, 8)**2]); beta, res, *_ = np.linalg.lstsq(X, cm, rcond=None)
    import statsmodels.api as sm
    q = sm.OLS(cm, X).fit(); print("   quadratic p", round(q.pvalues[2], 4), "R2", round(q.rsquared, 3))
    pos_sl = [stats.linregress(np.arange(1, 8), M[i]).slope for i in range(6)]; print("   position slopes", np.round(pos_sl, 2))

# between-system difference
d_cyc = KODA.mean(0) - TMS.mean(0); d_pos = KODA.mean(1) - TMS.mean(1)
for nm, d in (("cycles", d_cyc), ("positions", d_pos)):
    t = d.mean()/(d.std(ddof=1)/np.sqrt(len(d))); h = stats.t.ppf(0.975, len(d)-1)*d.std(ddof=1)/np.sqrt(len(d))
    print(f"diff by {nm}: {d.mean():.2f} CI [{d.mean()-h:.2f}, {d.mean()+h:.2f}] t({len(d)-1}) = {t:.1f}")
# serial dependence of cycle-mean differences
e = d_cyc - d_cyc.mean(); r1 = (e[1:]*e[:-1]).sum()/(e**2).sum(); print("lag-1 autocorr of cycle differences", round(r1, 3))
# HAC (Newey-West, lag 1) standard error for the mean difference
import statsmodels.api as sm
hac = sm.OLS(d_cyc, np.ones(7)).fit(cov_type="HAC", cov_kwds=dict(maxlags=1)); print("HAC SE", round(hac.bse[0], 3), "naive SE", round(d_cyc.std(ddof=1)/np.sqrt(7), 3))
# mixed model: T ~ system + system:cycle (linear trend), random intercept of position (nested in system), AR not estimable -> cycle random effect
rows = []
for sname, M in (("KODA", KODA), ("TMS", TMS)):
    for i in range(6):
        for j in range(7): rows.append(dict(T=M[i, j], sys=sname, pos=f"{sname}_{pos[i]}", cyc=j+1))
df = pd.DataFrame(rows); df["one"] = 1
vc = {"pos": "0 + C(pos)", "cyc": "0 + C(cyc)"}
mm = smf.mixedlm("T ~ C(sys, Treatment('TMS'))", df, groups="one", vc_formula=vc, re_formula="0").fit(reml=True)
print(mm.summary())
est = mm.params.iloc[1]; se = mm.bse.iloc[1]; print("mixed diff", round(est, 2), "+-", round(1.96*se, 2))
tcrit = stats.t.ppf(0.975, 6)
print(f"Newey-West (1 lag) cycle-level 95% CI: {d_cyc.mean()-tcrit*hac.bse[0]:.1f} - {d_cyc.mean()+tcrit*hac.bse[0]:.1f} C")

# Gay-Lussac plausibility check (Sect. 2.5, 3.3): uncertainty propagation by Monte Carlo
T = KODA.mean(0)                                   # cycle-mean temperatures
P = 9.18 + 0.0305*(T - T[0])                       # cycle-mean pressures (9.18 -> 9.35 bar); replace by the logged values
ideal = (P.mean() + 1.013)/(T.mean() + 273.15)
rng = np.random.default_rng(2026); sl = []
for _ in range(20_000):
    eP = rng.uniform(-0.1, 0.1, (6, 7)).mean(0); eT = rng.uniform(-1, 1, (6, 7)).mean(0)
    sl.append(stats.linregress(T + eT, P + eP).slope)
sl = np.array(sl); lo, hi = np.percentile(sl, [2.5, 97.5])
print(f"ideal-gas slope {ideal:.4f} bar/K; propagated 95% range {lo:.4f}-{hi:.4f} (+-{(hi-lo)/2:.3f}); "
      f"compliance consistent up to {100*(ideal/lo - 1)/(P.mean() + 1.013):.1f} %/bar")
Pt = (8.74 + 8.9)/2 + 1.013; Tt = 39.8 + 273.15
print(f"TMS: ideal {Pt/Tt:.4f} bar/K, apparent 0.079 bar/K = {0.079/(Pt/Tt):.1f} x ideal")
