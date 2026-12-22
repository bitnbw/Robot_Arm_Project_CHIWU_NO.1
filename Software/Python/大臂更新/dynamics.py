"""Inverse dynamics for a serial 6R chain in a common reference pose, SI units."""
import numpy as np

def skew(v):
    x,y,z=v
    return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])

def rotation(u,q):
    k=skew(u)
    return np.eye(3)+np.sin(q)[...,None,None]*k+(1-np.cos(q))[...,None,None]*(k@k)

def combine(parts):
    mass=sum(m for m,c,I in parts)
    if mass==0:return 0.,parts[0][1],np.zeros((3,3))
    center=sum(m*c for m,c,I in parts)/mass
    inertia=sum(I-m*skew(c-center)@skew(c-center) for m,c,I in parts)
    assert np.linalg.eigvalsh(inertia).min()>-1e-10
    return mass,center,inertia

def solve(axes,bodies,q,dq=None,ddq=None):
    """q,dq,ddq are (frames, joints). Torque is actuator effort, excluding drives/losses."""
    q=np.atleast_2d(q)
    if dq is None:dq=np.zeros_like(q)
    if ddq is None:ddq=np.zeros_like(q)
    N,K=q.shape
    assert len(axes)==len(bodies)==K
    F=np.zeros((N,K,3));M=np.zeros_like(F);O=F.copy();U=F.copy()
    V=np.zeros(N);T=V.copy()
    R=np.broadcast_to(np.eye(3),(N,3,3))
    p,w,alpha,a,v=np.zeros((5,N,3))
    last=np.zeros(3)
    def mv(A,x):return np.einsum('nij,nj->ni',A,x)
    def offset(r):
        vr=np.cross(w,r)
        return v+vr, a+np.cross(alpha,r)+np.cross(w,vr)
    for i,((o,u),(m,c,I)) in enumerate(zip(axes,bodies)):
        r=R@(o-last)
        p=p+r
        v,a=offset(r)
        z=R@u
        O[:,i]=p; U[:,i]=z
        dw=dq[:,i,None]*z
        alpha=alpha+ddq[:,i,None]*z+np.cross(w,dw)
        w=w+dw
        R=R@rotation(u,q[:,i])
        last=o
        rc=R@(c-o)
        vc,ac=offset(rc)
        J=R@I@R.transpose(0,2,1)
        h=mv(J,w)
        F[:,i]=m*(ac+[0.,0.,9.81])
        M[:,i]=np.cross(rc,F[:,i])+mv(J,alpha)+np.cross(w,h)
        V+=m*9.81*(p+rc)[:,2]
        T+=.5*np.sum(m*vc*vc+w*h,axis=1)
    for i in range(K-2,-1,-1):
        M[:,i]+=M[:,i+1]+np.cross(O[:,i+1]-O[:,i],F[:,i+1])
        F[:,i]+=F[:,i+1]
    return dict(tau=np.sum(U*M,axis=2),force=F,moment=M,points=O,potential=V,kinetic=T,
                end=p,orientation=R,base=M[:,0]+np.cross(O[:,0],F[:,0]))

def quintic(start,end,duration,n):
    s=np.linspace(0,1,n)[:,None]
    d=end-start
    return (s[:,0]*duration,start+(10*s**3-15*s**4+6*s**5)*d,
            30*s**2*(1-s)**2*d/duration,60*s*(1-s)*(1-2*s)*d/duration**2)

def validate(axes,bodies,q):
    # Gravity equals the finite difference gradient of potential energy.
    h=1e-6
    eye=np.eye(len(q))
    def pot(x):return solve(axes,bodies,x)['potential']
    err=max(abs((pot(q+h*eye)-pot(q-h*eye))/(2*h)-solve(axes,bodies,q)['tau'][0]))
    assert err<1e-6,err
    # Extract joint mass matrix by applying unit accelerations.
    qq=np.tile(q,(len(q),1))
    A=solve(axes,bodies,qq,ddq=eye)['tau']-solve(axes,bodies,q)['tau']
    assert np.allclose(A,A.T,atol=1e-10)
    assert np.linalg.eigvalsh(A).min()>0
    return err,np.linalg.eigvalsh(A).min()
