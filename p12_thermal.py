"""Paper 12: lumped thermal model (Eq. 5), hysteresis relay (Eq. 6) and Arrhenius ageing index (Eq. 7)."""
import numpy as np
from scipy.integrate import solve_ivp

BASE = dict(tau=1.6, tau_w=0.45, k_w=0.25, Tw=25.0, dTref=35.2, T0=63.0, Ton=70.0, Toff=66.0,
            latency=0.0, noise=0.0, flow=1.0, dt=10/3600, t0=7.0, t1=19.0, Ea=90e3, Tref=333.0)
PHASES = [(10, 0.55), (18, 1.30), (3, 0.80), (17, 0.95)]   # min, factor of dTref (48-min cycle)
R = 8.314

def Ta(t):  return 39 + 7*np.cos(2*np.pi*(t-15)/16)
def dTL(t, p):
    m = ((t - p["t0"])*60) % 48; acc = 0
    for dur, f in PHASES:
        if m < acc + dur: return f*p["dTref"]
        acc += dur
    return PHASES[-1][1]*p["dTref"]

def simulate(p, mode="hyst", seed=0, method="rk4"):
    """mode: 'none', 'hyst' (Ton/Toff), 'relay' (single threshold, no hysteresis), 'cont60' (spray whenever T > 60)."""
    rng = np.random.default_rng(seed)
    n = int(round((p["t1"]-p["t0"])/p["dt"])); t = p["t0"] + np.arange(n+1)*p["dt"]
    T = np.empty(n+1); T[0] = p["T0"]; u = np.zeros(n+1); hist = [p["T0"]]
    lag = int(round(p["latency"]/60/p["dt"])); state = 0; switches = 0
    kw = p["k_w"]                         # spray effectiveness, proportional to the water flow (half flow: k_w = 0.125)
    for i in range(n):
        meas = T[max(0, i-lag)] + (rng.normal(0, p["noise"]) if p["noise"] > 0 else 0.0)
        if mode == "hyst":
            new = 1 if meas >= p["Ton"] else (0 if meas <= p["Toff"] else state)
        elif mode == "relay":
            new = 1 if meas >= p["Ton"] else 0
        elif mode == "cont60":
            new = 1 if meas > 60 else 0
        else:
            new = 0
        switches += (new == 1 and state == 0); state = new; u[i] = state
        f = lambda tt, TT: (Ta(tt) + dTL(tt, p) - TT)/p["tau"] - state*kw*(TT - p["Tw"])/p["tau_w"]
        if method == "euler":
            T[i+1] = T[i] + p["dt"]*f(t[i], T[i])
        else:   # classical RK4 with phase/control frozen over the step
            k1 = f(t[i], T[i]); k2 = f(t[i]+p["dt"]/2, T[i]+p["dt"]/2*k1); k3 = f(t[i]+p["dt"]/2, T[i]+p["dt"]/2*k2); k4 = f(t[i]+p["dt"], T[i]+p["dt"]*k3)
            T[i+1] = T[i] + p["dt"]/6*(k1+2*k2+2*k3+k4)
    u[-1] = state
    TK = T + 273.15
    A = np.trapezoid(np.exp(p["Ea"]/R*(1/p["Tref"] - 1/TK)), t)/(t[-1]-t[0])   # Eq. (7), t from 0 to t_s, T in K
    duty = u[:-1].mean(); water = duty*(p["t1"]-p["t0"])*60*4*p["flow"]/1000   # m3 per tyre (4 nozzles x 1 L/min)
    sel = (t >= 11) & (t <= 19)
    return dict(peak=T.max(), mean=np.trapezoid(T, t)/(t[-1]-t[0]), mean11_19=T[sel].mean(), above70=(T[:-1] > 70).mean()*(p["t1"]-p["t0"]),
                A=A, duty=duty, switches=switches, water=water, t=t, T=T, u=u)

def row(p, mode="hyst", noise_reps=0, method="rk4"):
    if noise_reps:
        rs = [simulate(p, mode, seed=s, method=method) for s in range(noise_reps)]
        return {k: np.mean([r[k] for r in rs]) for k in ("peak", "mean", "A", "duty", "switches", "water", "above70")}
    return simulate(p, mode, method=method)

if __name__ == "__main__":
    M = "rk4"                                   # solver used in the paper (Sect. 2.6)
    b0 = row(BASE, "none", method=M); b1 = row(BASE, "hyst", method=M)
    print("Table 3 (no cooling | hysteresis 70/66 C):")
    for k, f in (("peak", "{:.1f}"), ("mean", "{:.1f}"), ("mean11_19", "{:.1f}"), ("above70", "{:.2f}"), ("A", "{:.2f}")):
        print(f"  {k:10s} {f.format(b0[k])} | {f.format(b1[k])}")
    print(f"  ageing change {100*(b1['A']/b0['A']-1):.0f}%   duty {100*b1['duty']:.0f}%   switchings {b1['switches']}   water {b1['water']:.3f} m3")
    print("Table 4 (one parameter at a time):")
    def sens(name, mode="hyst", **upd):
        p = dict(BASE); p.update(upd); nr = 50 if p["noise"] > 0 else 0
        r0 = row(p, "none", method=M); r1 = row(p, mode, noise_reps=nr, method=M)
        water = r1["duty"]*(p["t1"]-p["t0"])*60*4*upd.get("_flow", 1.0)/1000
        print(f"  {name:28s} peak {r1['peak']:.1f}  ageing {100*(r1['A']/r0['A']-1):.0f}%  water {water:.3f}  switchings {r1['switches']:.0f}")
    sens("base")
    for k, vs in (("tau", (1.2, 2.0)), ("tau_w", (0.30, 0.60)), ("k_w", (0.15, 0.35)), ("latency", (2, 5))):
        for v in vs: sens(f"{k} {v}", **{k: v})
    sens("noise SD 1 C", noise=1.0)
    sens("thresholds 72/68", Ton=72, Toff=68); sens("thresholds 68/64", Ton=68, Toff=64)
    sens("half nozzle flow", k_w=0.125, _flow=0.5)
    sens("continuous spray > 60 C", mode="cont60")
    sens("relay without hysteresis", mode="relay")
    sens("relay without hysteresis, noise", mode="relay", noise=1.0)
