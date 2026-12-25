"""Self-test of final_checks_mc.py: analytic Jacobian against differences, and fits of an exactly linear model, whose error must equal the bound."""

import numpy as np, time, final_checks_mc as m
rng=np.random.default_rng(0)
s=m.w.Set(m.U,5)
# synthetic forward model: exact linear model of the bound -> fit error must equal the CRLB
co=np.zeros((10,len(m.MONO),2))
idx=[int(np.flatnonzero((m.MONO==np.eye(8,dtype=int)[k]).all(1))[0]) for k in range(8)]
T=np.tan(np.radians(5))
for i,b in enumerate(s.bl):
    D=s.D[b['uid']][1.0]
    # derivatives in z = (wm,a,bow,foot,round,t,nsi,nox)
    dw,dt,da=D['w'],D['t'],D['a']; k=np.radians(1)/np.cos(np.radians(5))**2*220
    z=[dw,da+dw*k,s.col(b['uid'],'bow'),s.col(b['uid'],'foot20'),s.col(b['uid'],'round20'),dt+dw*T,D['nsi'],D['nox']]
    for j in range(8): co[i,idx[j]]=z[j]*m.BOX[j]/m.SN
q=m.truths(rng,400)
Y0=np.einsum('nib,ibk->nik',m.basis(m.to_z(m.inputs(q))/m.BOX),co)
cap={}
real=m.least_squares
def ls(f,x0,jac,**k):
    if 'x' not in cap:
        x=x0+rng.normal(size=38); J=jac(x); e=1e-6
        N=np.array([(f(x+e*v)-f(x-e*v))/(2*e) for v in np.eye(38)]).T
        cap['x']=1; print('jacobian max abs err',np.abs(J-N).max(),'scale',np.abs(J).max())
    return real(f,x0,jac=jac,**k)
m.least_squares=ls
P0=np.zeros((400,38)); P0[:,3:5]=q[:,3:5]+rng.standard_normal((400,2))*m.PRI[3:5]
t=time.time(); est,ok=m.fit_many(co,Y0+rng.standard_normal(Y0.shape),P0,[np.zeros(38)])
e=est[:,2]-q[:,2]; print('rms',np.sqrt(np.mean(e**2)),'bound',m.linear_model()[2],'failed',(ok[:,0]==0).sum(),time.time()-t,'s')
