"""Calibration of the unsprayed model on KODA cycles 1-4, prediction of cycles 5-7 (Sects. 2.6, 3.3)."""
import numpy as np
K=np.array([[63,64,65,66,67,68,69],[64,65,65,67,69,70,71],[57,57,58,59,60,61,62],[60,61,61,62,63,65,66],[60,60,61,61,64,64,66],[58,58,58,59,60,61,62]],float)
TMS=np.array([[35,36,36,37,37,36,35],[35,35,35,35,36,35,35],[42,43,43,44,44,43,44],[41,42,42,43,43,42,43],[40,40,40,40,41,41,42],[40,42,41,41,43,42,43]],float)
def fit(tau,lam,free_init=False):
    # T_{k+1}=a T_k+(1-a)(m+d_p+g*k); d_p penalised; one-step on measured T_k (cycles 1-4) 
    a=np.exp(-.8/tau); A=[];y=[]
    for p in range(6):
        for k in range(3):
            r=np.zeros(8); r[0]=1; r[1+p]=1; r[7]=k; A.append((1-a)*r); y.append(K[p,k+1]-a*K[p,k])
    A=np.array(A);y=np.array(y); P=np.zeros((6,8)); P[:,1:7]=np.eye(6)*np.sqrt(lam)
    th=np.linalg.lstsq(np.vstack([A,P]),np.r_[y,np.zeros(6)],rcond=None)[0]; return a,th
def traj_fit(tau,lam):
    # full trajectory fit from fitted T_1 (24 readings), parameters: T1_p(6), m, d_p(6), g
    a=np.exp(-.8/tau); 
    def row(p,k):
        r=np.zeros(14); r[p]=a**k
        for j in range(k): c=(1-a)*a**(k-1-j); r[6]+=c; r[7+p]+=c; r[13]+=c*j
        return r
    A=np.array([row(p,k) for p in range(6) for k in range(4)]); y=np.array([K[p,k] for p in range(6) for k in range(4)])
    P=np.zeros((6,14)); P[:,7:13]=np.eye(6)*np.sqrt(lam); th=np.linalg.lstsq(np.vstack([A,P]),np.r_[y,np.zeros(6)],rcond=None)[0]
    f=np.array([[row(p,k)@th for k in range(7)] for p in range(6)]); e=f-K
    return th,np.sqrt((e[:,:4]**2).mean()),np.sqrt((e[:,4:]**2).mean()),np.abs(e[:,4:]).mean(),e[:,4:].mean()
if __name__=='__main__':
    for lam in(1e-6,1e-4,1e-3,1e-2,.1,1):
        print('traj lam',lam,[tuple(round(x,2) for x in traj_fit(t,lam)[1:]) for t in(.8,1.6,3,5)])
        for t in(1.6,):
            a,th=fit(t,lam); f=K[:,:4].copy(); 
            e1=np.array([[a*K[p,k]+(1-a)*(th[0]+th[1+p]+th[7]*k)-K[p,k+1] for k in range(3)] for p in range(6)])
            T=K[:,3].copy(); E=[]
            for k in range(3,6): T=a*T+(1-a)*(th[0]+th[1:7]+th[7]*k); E.append(T-K[:,k+1])
            E=np.array(E); print('  one-step',round(np.sqrt((e1**2).mean()),2),round(np.sqrt((E**2).mean()),2),round(np.abs(E).mean(),2),round(E.mean(),2),th.round(2))
