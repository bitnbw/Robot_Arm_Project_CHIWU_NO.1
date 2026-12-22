"""HY 6R analytic IK and differential correction. Input degrees and mm. No angle jumps through joint stops."""
from pathlib import Path
import sys,math,csv,json
import numpy as np
ROOT=Path(__file__).resolve().parent
BASE=ROOT.parent
sys.path.insert(0,str(BASE/'HY雅可比'))
import hyjac as h
lo,hi=h.LIMITS
A,B,H,D=h.A,h.B,h.H,math.radians(h.DELTA)
pi=math.pi
def write(fn,head,rows):
    with (ROOT/fn).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f);w.writerow(head.split())
        for row in rows:w.writerow([f'{x:.12g}' if isinstance(x,(float,np.floating)) else x for x in row])
def pose(q,tool=1):
    base=h.xyz(q);return h.tcp(base,tool),base[2]
def wrap(a):return (a+pi)%(2*pi)-pi
def reps(a):
    if abs(abs(a)-pi)<1e-10:return [-pi,pi]
    return [wrap(a)]
def rxerr(F,G):
    M=F@G.swapaxes(-1,-2)
    return np.arctan2(np.linalg.norm(M-np.swapaxes(M,-1,-2),axis=(-1,-2))/np.sqrt(8),.5*(np.trace(M,axis1=-2,axis2=-1)-1))
def ik(p,F,seed=h.HOME,tool=1):
    """All regular solutions within scans. Singular fibres use seed or finite representatives."""
    p=np.asarray(p,float);F=np.asarray(F,float);seed=np.radians(seed)
    if tool not in (0,1,2) or p.shape!=(3,) or F.shape!=(3,3) or not np.isfinite(p).all() or not np.isfinite(F).all() or np.max(abs(F.T@F-np.eye(3)))>1e-7 or np.linalg.det(F)<0:raise ValueError('invalid target SE(3)')
    x,y=F[:,0],F[:,1]
    w=p-(72 if tool==0 else 141)*x-(50*y if tool==2 else 0.)
    r=math.hypot(w[0],w[1]);z=w[2]-H
    cb=(r*r+z*z-A*A-B*B)/(2*A*B)
    if abs(cb)>1+1e-11:return np.empty((0,6))
    beta=math.acos(min(1.,max(-1.,cb)))
    # CAD reference transforms lose about 4e-11 mm at full extension. Merge both roots below ~0.0003 nm.
    if beta<2e-6:beta=0.
    yaw=math.atan2(w[1],w[0])
    shoulders=[(t,sg*r) for sg in [1,-1] for t in reps(wrap(yaw+(0 if sg>0 else pi)))] if r>1e-8 else [(t,0.) for t in sorted(set([seed[0],0.,pi/2,-pi/2,pi,-pi]))]
    out=[]
    def append(vals):
        q=np.degrees(vals)
        if (q<lo-1e-7).any() or (q>hi+1e-7).any():return
        q=np.clip(q,lo,hi)
        if not any(abs(q-a).max()<1.e-7 for a in out):out.append(q)
    for t,rho in shoulders:
        ct,st=math.cos(t),math.sin(t)
        V=np.array([-st,ct,0])
        for b in ([beta,-beta] if beta else [0.]):
            a=wrap(math.atan2(z,rho)-math.atan2(B*math.sin(b),A+B*math.cos(b)))
            if not (23-1e-7<=math.degrees(a)<=157+1e-7 and -32-1e-7<=math.degrees(b)<=153+1e-7):continue
            v=a+b+D;cv,sv=math.cos(v),math.sin(v)
            U=np.array([ct*cv,st*cv,sv]);N=np.array([-ct*sv,-st*sv,cv])
            s=x@V;l=-x@N;c=x@U
            chi=math.atan2(math.hypot(s,l),c)
            if chi<1e-10:
                psi=math.atan2(y@N,y@V)
                for k in (-1,0,1):
                    tot=psi+2*pi*k
                    if abs(tot)>2*pi+1.e-12:continue
                    mi=max(-pi,tot-pi);ma=min(pi,tot+pi)
                    for j4 in [min(ma,max(mi,(tot+seed[3]-seed[5])/2)),tot/2,mi,ma]:
                        append([t,a,b,j4,-D,tot-j4])
            else:
                for sg in (1,-1):
                    j5=sg*chi-D
                    if not -128.0000001<=math.degrees(j5)<=94.0000001:continue
                    for j4 in reps(math.atan2(sg*s,sg*l)):
                        v5=math.cos(j4)*V+math.sin(j4)*N
                        j6=math.atan2(x@np.cross(v5,y),v5@y)
                        for e in reps(j6):append([t,a,b,j4,j5,e])
    return np.array(out).reshape(-1,6)
def rotvec(M):
    a=rxerr(M,np.eye(3))
    if a>pi-1.e-5:raise ValueError('use IK first for large orientation errors')
    return np.array([M[2,1]-M[1,2],M[0,2]-M[2,0],M[1,0]-M[0,1]])*(.5 if a<1e-10 else a/(2*math.sin(a)))
def dls(M,e,cut=.08,maxlam=.045):
    U,s,Vt=np.linalg.svd(M,full_matrices=False)
    lam=maxlam*math.sqrt(max(0.,1-(s[-1]/cut)**2))
    dq=Vt.T@((s/(s*s+lam*lam))*(U.T@e))
    return dq,lam,s[-1],np.linalg.norm(M@dq-e)
def refine(p,F,q,tool=1,n=60):
    q=np.array(q,float)
    def err(v):
        pos,R=pose(v,tool)
        return np.r_[(p-pos[0])/h.LC,rotvec(F@R[0].T)]
    for k in range(n+1):
        e=err(q);val=np.linalg.norm(e)
        if val<1e-9 or k==n:break
        step=np.degrees(dls(h.J(q,tool)[0],e)[0]);step*=min(1.,4./max(abs(step).max(),1e-10))
        for j in range(12):
            cand=np.clip(q+step*2**-j,lo,hi)
            if np.linalg.norm(err(cand))<val:break
        else:break
        q=cand
    return q,k,val
def branch(q):
    return ''.join('+' if x>1.e-8 else '-' if x<-1.e-8 else '0' for x in h.factors(q)[0])
