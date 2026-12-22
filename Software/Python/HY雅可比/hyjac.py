"""Differential model of the HY arm in the base frame. Public inputs degrees. J maps rad/s to [mm/s, rad/s]."""
from pathlib import Path
import csv, json, math,os
import numpy as np
HERE=Path(__file__).resolve().parent
WS=HERE.parent/'HY工作空间'
CAD=HERE.parent/'HY六轴'
A=250.;B=209.28509263681363;H=176.2;DELTA=16.659910753092948;LC=250.
TOOLS=('端面','同轴','偏置')
LIMITS=np.array([[-180,23,-32,-180,-128,-180],[180,157,153,180,94,180]],float)
HOME=np.array([0.,23,-23,0,0,0])
def data(name):
    with open(name,encoding='utf-8-sig') as f:return list(csv.reader(f))[1:]
def save(name,h,rows):
    with open(HERE/name,'w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(h.split())
        for row in rows:
            w.writerow([f'{v:.12g}' if isinstance(v,(float,np.floating)) else v for v in row])
def xyz(q):
    """Return axis origins (arbitrary point on each axis), directed unit axes, and tool rotation matrix."""
    t,a,b,c,d,e=np.radians(np.atleast_2d(q)).T
    ct,st=np.cos(t),np.sin(t);z=np.zeros_like(ct)
    X=np.stack([ct,st,z],1);Y=np.stack([-st,ct,z],1);Z=np.stack([z,z,z+1],1)
    def u(ang):return X*np.cos(ang)[:,None]+Z*np.sin(ang)[:,None]
    S=Z*H;E=S+A*u(a);W=E+B*u(a+b)
    h=np.radians(DELTA)
    D=u(a+b+h)
    Y5=Y*np.cos(c)[:,None]+np.cross(D,Y)*np.sin(c)[:,None]
    X6=D*np.cos(d+h)[:,None]-np.cross(D,Y5)*np.sin(d+h)[:,None]
    Y6=Y5*np.cos(e)[:,None]+np.cross(X6,Y5)*np.sin(e)[:,None]
    return np.stack([Z*0,S,E,W,W,W],1),np.stack([Z,-Y,-Y,D,Y5,X6],1),np.stack([X6,Y6,np.cross(X6,Y6)],2)
def tcp(base,tool=1):
    O,U,F=base
    return O[:,4]+(72. if tool==0 else 141.)*F[:,:,0]+(50.*F[:,:,1] if tool==2 else 0.)
def matrix(base,tool=1,L=LC):
    O,U,F=base;P=tcp(base,tool)
    return np.concatenate((np.cross(U,P[:,None,:]-O)/L,U),2).transpose(0,2,1)
def J(q,tool=1,L=LC):return matrix(xyz(q),tool,L)
def factors(q):
    v=np.radians(np.atleast_2d(q))
    return np.stack([A*np.cos(v[:,1])+B*np.cos(v[:,1]+v[:,2]),np.sin(v[:,2]),np.sin(v[:,4]+np.radians(DELTA))],1)
def yosh(q,L=LC):return abs(A*B*factors(q).prod(1))/L**3
def sv(J):return np.linalg.svd(J,compute_uv=False)
def cond(s):
    return np.divide(s[:,0],s[:,-1],out=np.full(len(s),np.inf),where=s[:,-1]>1.e-10)
def planar(q,L=LC):
    """Task [radial velocity, vertical velocity, pitch rate] wrt J2,J3,J5. Valid on planar branches."""
    q=np.atleast_2d(q);a=np.radians(q[:,0])
    j=J(q,1,L)[:,:,[1,2,4]]
    return np.stack([j[:,0]*np.cos(a)[:,None]+j[:,1]*np.sin(a)[:,None],j[:,2],j[:,3]*np.sin(a)[:,None]-j[:,4]*np.cos(a)[:,None]],axis=1)
def five(q,L=LC):
    O,U,F=xyz(q)
    return np.concatenate([matrix((O,U,F),1,L)[:,:3],F[:,:,1:].transpose(0,2,1)@U.transpose(0,2,1)],1)
def load_pivot():
    d=np.load(WS/'pivot_area.npz')
    return d['rz'],d['q']
def fixed():
    rz,q=load_pivot()
    return q[((rz==[300,300]).all(1))][0]
def chunks(n,c=8192):
    for k in range(0,n,c):yield slice(k,min(n,k+c))
def wrap(a):return (a+180)%360-180
def stats(q,tool=1,L=LC):
    base=xyz(q);M=matrix(base,tool,L);s=sv(M);v=sv(M[:,:3])*L
    return np.column_stack([s[:,-1],s[:,0],cond(s),yosh(q,L),v[:,-1],v[:,0],cond(v),v.prod(1)*1e-9])
if __name__=='__main__':
    q=HOME;print('J(default mm,rad)',J(q,L=1)[0].round(5))
    print('sigma',stats([q,fixed()[0],fixed()[-1]]))
    print('det check',np.linalg.det(J(q)),yosh(q))
