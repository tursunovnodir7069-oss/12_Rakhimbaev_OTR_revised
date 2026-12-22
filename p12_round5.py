"""Round-5 additions: sensitivity of the controller to tau = 0.8-5 h; fitted starting temperatures."""
from p12_sampling import sim
from p12_calibration import traj_fit
P=['front L','front R','rear L in','rear L out','rear R in','rear R out']
if __name__=='__main__':
    print('tau  uncooled peak mean A | cooled peak, ageing change (own uncooled run), duty %, water m3, activations')
    for t in(.8,1.2,1.6,2.,3.,5.):
        u=sim(tau=t,cool=False); c=sim(tau=t); print('%.1f  %.1f %.1f %.2f | %.1f %.0f%% %.1f %.2f %d'%(t,u['peak'],u['mean'],u['A'],c['peak'],100*(c['A']/u['A']-1),100*c['duty'],c['water'],c['act']))
    print('delta T_ref rescaled so that the uncooled peak stays 80.5 C')
    for t in(.8,1.6,3.,5.):
        lo,hi=20.,80.
        for _ in range(40):
            m=(lo+hi)/2
            if sim(tau=t,cool=False,ref=m)['peak']<80.5: lo=m
            else: hi=m
        u=sim(tau=t,cool=False,ref=m); c=sim(tau=t,ref=m); print('%.1f ref %.1f | peak %.1f mean %.1f | %.1f %.0f%% %.1f %.2f %d'%(t,m,u['peak'],u['mean'],c['peak'],100*(c['A']/u['A']-1),100*c['duty'],c['water'],c['act']))
    for t in(.8,1.6,5.): print('tau',t,'starting temperatures',dict(zip(P,[round(float(x),1) for x in traj_fit(t,1e-3)[0][:6]])))
