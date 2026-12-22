"""Rigid-chain workspace at HY geometry. Length unit mm. Run from this directory."""
import sys,os,time,csv,json
from pathlib import Path
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'HY六轴'))
import cad
from motion import *
from scipy.spatial import ConvexHull
from scipy.stats import qmc
import itertools
def export(fn,h,rows):save(out/fn,h,rows)
low=np.array([-180.,23,-32,-180,-128,-180]);high=np.array([180.,157,153,180,94,180])
groupset=[np.where(groups==k)[0] for k in range(7)]
z0=176.2
baseline=kin(home)
def mv(A,x):return (A@x[...,None])[...,0]
def T(A):return A.swapaxes(-1,-2)
def norm(x):return np.sqrt(np.sum(x*x,axis=-1))
def fk(q):
    q=np.atleast_2d(q)
    R=np.broadcast_to(np.eye(3),(len(q),3,3));t=np.zeros((len(q),3))
    Rs=[R];ds=[t];o=[];a=[]
    for p,u,w in zip(coord,dirs,np.radians(zero+sign*q).T):
        v=R@p+t;o.append(v);a.append(R@u)
        R=R@rotation(u,w);t=v-R@p
        Rs.append(R);ds.append(t)
    return np.array(Rs),np.array(ds),np.array(o),np.array(a)
def sample(n):
    return qmc.scale(qmc.Sobol(6,scramble=True,seed=121807).random_base2(n),low,high)
# Local orthogonal frame selected for tight boxes, without simplified kinematics.
def basis(x,y):
    v=x/norm(x);w=np.cross(v,y);w=w/norm(w)
    return np.stack([v,np.cross(w,v),w],axis=1)
b0=baseline[0]
F=[np.eye(3),b0[1].T, basis(coord[2]-coord[1],Y),basis(dirs[3],Y),basis(dirs[3],dirs[4]),basis(dirs[5],dirs[4]),basis(dirs[5],dirs[4])]
# Outer envelopes built directly from all triangle vertices of each rigid group.
# g0 stationary, g1 shoulder, g2 upper arm, g3 elbow, g4 forearm, g5 wrist, g6 tool.
def prepare():
    data={}
    for l in range(7):
        for k in groupset[l]:
            i=ix[k];v=triangles(i)
            p=v@F[l]
            data['b'+str(i)]=np.array([p.min(0),p.max(0)])
            # keep convex vertices for exact lowest-z; all original mesh vertices enclosed
            pts=np.unique(v,axis=0)
            try:g=pts[ConvexHull(pts).vertices]
            except Exception:g=pts
            data['h'+str(i)]=g
        print('group',l,'hull vertices',sum(len(data['h'+str(ix[k])]) for k in groupset[l]),flush=True)
    for l in range(1,6):
        g=np.concatenate([data['h'+str(ix[k])] for k in groupset[l]])
        data['g'+str(l)]=g[ConvexHull(g).vertices]
    np.savez(out/'bounds.npz',**data)
def groups_of(i):return [ix[k] for k in groupset[i]]
def obb(items,frame):
    b=np.array([db['b'+str(i)] for i in items])
    lo=b[:,0].min(0);hi=b[:,1].max(0)
    return frame@(.5*(hi+lo)),.5*(hi-lo)+.00001
def frames(R,d):
    return [R[i]@F[i] for i in range(7)]
def box_world(B,R,d,l):
    return R[l]@B[0]+d[l],B[1]
def maybe(A,B,ca,ha,cb,hb,extra=0.):
    # 6 face normals of outer OBBs. Nonseparation only marks candidates for further tests.
    u=cb-ca;m=T(A)@B
    return (np.all(np.abs(mv(T(A),u))<=np.abs(m)@hb+ha+extra,axis=1)&
            np.all(np.abs(mv(T(B),u))<=np.abs(T(m))@ha+hb+extra,axis=1))
def batch(data,sz):
    for i in range(0,len(data),sz):yield data[i:i+sz]
if __name__=='__main__' and not (out/'bounds.npz').exists():prepare()
if (out/'bounds.npz').exists():
    db=dict(np.load(out/'bounds.npz'))
    parts0={l:groups_of(l) for l in range(6)}
    parts0[6]=[900,901];parts0[7]=[900,902];parts0[8]=[900]
    box={l:obb(b,F[min(6,l)]) for l,b in parts0.items()}
    for l in range(1,6):print('g',l,box[l][1].round(1),len(db['g'+str(l)]),flush=True) if __name__=='__main__' else None
