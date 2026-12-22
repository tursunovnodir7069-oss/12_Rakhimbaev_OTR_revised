"""Simulated hysteresis spray cooling, eqs. (5)-(7): base case, controller sampling interval,
sensor transmission interval and noise with a moving average."""
import numpy as np
H=3600.; N=12*360; dt=10.
def Ta(t): return 39+7*np.cos(2*np.pi*(t-15)/16)
def load(t):
    m=round((t-7)*3600)%2880/60; return .55 if m<10 else 1.30 if m<28 else .80 if m<31 else .95
def sim(tau=1.6,tw=.45,kw=.25,on=70.,off=66.,interval=10.,lat=0.,noise=0.,ma=1,seed=0,cool=True,T0=63.,ref=35.2,phase=0.):
    """interval: s between readings used by the controller (last value held); ma: moving average length"""
    rng=np.random.default_rng(seed); T=T0; u=0; Ts=[T]; us=[]; hist=[]; step=int(round(interval/dt)); ph=int(round(phase/dt)); dl=int(round(lat/dt)); sw=0; buf=[]
    e=rng.standard_normal(N)*noise
    f=lambda T,t,u:(Ta(t)+ref*load(t)-T)/tau-u*kw*(T-25)/tw
    for i in range(N):
        t=7+i*dt/H; hist.append(T+e[i])
        if cool and (i-ph)%step==0 and i-dl>=0:
            buf.append(hist[i-dl]); x=np.mean(buf[-ma:]); un=1 if x>=on else 0 if x<=off else u
            sw+=un>u; u=un
        h=dt/H; k1=f(T,t,u);k2=f(T+h/2*k1,t+h/2,u);k3=f(T+h/2*k2,t+h/2,u);k4=f(T+h*k3,t+h,u)
        T+=h/6*(k1+2*k2+2*k3+k4); Ts.append(T); us.append(u)
    Ts=np.array(Ts); a=np.exp(90000/8.314*(1/333-1/(Ts+273.15))); A=(a[1:]+a[:-1]).mean()/2
    duty=np.mean(us); return dict(peak=Ts.max(),mean=Ts.mean(),A=A,duty=duty,water=duty*12*60*4/1000,act=sw)
if __name__=='__main__':
    b=sim(cool=False); print('uncooled',b); A0=b['A']
    def show(nm,rs):
        g=lambda k:np.mean([r[k] for r in rs]); print('%-34s peak %.2f  ageing %.1f%%  duty %.2f%%  water %.3f  act %.1f'%(nm,g('peak'),100*(g('A')/A0-1),100*g('duty'),g('water'),g('act')))
    show('base 10 s',[sim()])
    for s in(15,30,60,120): 
        show('interval %d s'%s,[sim(interval=s if s!=15 else 20,phase=p) for p in range(0,s if s!=15 else 20,10)])
    for s in(10,30,60): show('interval %d s, noise 1 C'%s,[sim(interval=s,noise=1.,seed=k) for k in range(50)])
    for s in(30,60): show('interval %d s, noise 1, MA5'%s,[sim(interval=s,noise=1.,ma=5,seed=k) for k in range(50)])
    for band in(1,2,3,4,6): 
        show('band %d C'%band,[sim(off=70-band)]); show('band %d C, 60 s, noise 1'%band,[sim(off=70-band,interval=60,noise=1.,seed=k) for k in range(50)])
    for s in(10,30,60): show('relay (no band), %d s'%s,[sim(off=69.99999,interval=s)]); show('relay, %d s, noise 1'%s,[sim(off=69.99999,interval=s,noise=1.,seed=k) for k in range(20)])
    show('tau 1.2',[sim(tau=1.2)]);show('lat 5min',[sim(lat=300)])
