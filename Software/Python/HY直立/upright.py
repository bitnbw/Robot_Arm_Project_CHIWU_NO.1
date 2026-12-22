"""HY perpendicular microphone. q in degrees. Coordinates and geometry in mm."""
from pathlib import Path
import sys,math,itertools,json
import numpy as np
SOURCE=Path(__file__).resolve().parent
PROJECT=SOURCE.parents[2]
DIR=PROJECT/'build'
DIR.mkdir(exist_ok=True)

def input_path(name):
    # Prefer regenerated inputs, falling back to the archived baseline.
    if (DIR/name).is_file():
        return DIR/name
    return (PROJECT/'Simulation'/'Results' if name.endswith('.csv') else SOURCE)/name

sys.path.insert(0,str(SOURCE.parent/'HY轨迹'))
import loads as old
from loads import h,ik,lo,hi,re,c,dyn,spline,env,margin,cap,duration,sample,CAP,rxerr,yaw,brentq
import screen as sc
from functools import lru_cache
@lru_cache(None)
def updated_plate(i):
    # Signed tetra volume second moments. Use exact SW volume for mass and current instance transform.
    x=np.fromfile(h.CAD/'tri'/(c.g[i]['id']+'.bin'),np.float32).astype(float).reshape(-1,3,3)
    v=np.linalg.det(x)/6;v/=v.sum();s=x.sum(1);p=v@s/4
    Q=np.einsum('i,ijk->jk',v,x.transpose(0,2,1)@x+s[:,:,None]*s[:,None,:])/20-np.outer(p,p)
    m=float(c.g[i]['volume'])*(1190 if i!=174 else 2700)
    return m,c.P(i)/1000+c.A(i)@p,m*c.A(i)@(np.trace(Q)*np.eye(3)-Q)@c.A(i).T
@lru_cache(None)
def rods(servo):
    data=[]
    for j,n,m,p,I in old.old.build()[1]:
        if j!=2 or not n.split()[0].isdigit():continue
        i=int(n.split()[0]);D=c.A(i)@old.old.A(i).T
        data.append(updated_plate(i) if i in (98,99) else (m,c.P(i)/1000+D@(p-old.old.P(i)),D@I@D.T))
    data.append(old.old.cylinder(.362,c.coord[2]/1000,c.Y,.057,.0533))
    links=old.bodies(servo=servo)
    links[1]=dyn.combine(data)
    return links[:5]
from ik import write as _write
def write(name,header,rows):_write(DIR/name,header,rows)
def seq(r,z,az):return yaw(az)@[r,0,z]
def rot(deg):
    a=np.radians(np.asarray(deg));u=np.cos(a);v=np.sin(a);w=np.zeros_like(a)
    return np.stack([np.stack([u,v,w],-1),np.stack([v,-u,w],-1),np.stack([w,w,w-1],-1)],-2)
def cols(t):return np.reshape(t,(-1,1))
def norm(x):return np.linalg.norm(x,axis=-1)
def cross(x,y):return np.cross(x,y)
def peak(x):return np.max(abs(x),axis=0)
def save_csv(name,rows):
    rows=list(rows);write(name,' '.join(rows[0]),[list(r.values()) for r in rows])
def incl(F):
    return np.degrees(np.arctan2(norm(F[...,:2,2]),-F[...,2,2]))
class Mount:
    def __init__(self,L=162,height=41,radius=60,xlr=75):
        self.L=L;self.h=height;self.rad=radius;self.xlr=xlr
        self.bottom=81-height
        assert L-radius>76 and 0<self.bottom<=81
        # box bounds in [x6,y6,z6] relative W. Up is -z6. A rigid output reference disc occupies x=72..76.
        def upright(r,low,high):return [[L-r,-r,-high],[L+r,r,-low]]
        self.box=np.array([[[76,-14,-14],[L-radius+8,14,14]],upright(radius,-32,32),upright(26,-self.bottom,81+height),upright(16,-self.bottom-xlr,-self.bottom)],float)
        self.F=re.F[6];self.W=c.coord[4]
        self.front=min(self.box[:,0,0]);self.back5=max(((re.db['h'+str(i)]-self.W)@self.F[:,0]).max() for i in re.groups_of(5))
        assert self.front>self.back5+3.999
        self.ids=list(range(910,914))
        self.register()
    def register(self):
        for i,b in zip(self.ids,self.box):
            re.db['b'+str(i)]=self.F.T@self.W+b
        self.node=sc.Node(6,self.ids)
        pts=np.vstack([np.array(list(itertools.product(*b.T))) for b in self.box])
        self.cap=np.zeros(6);self.cap[5]=norm(pts-[53,0,0]).max()+.1
        for j in reversed(range(1,5)):self.cap[j]=self.cap[j+1]+norm(c.coord[j+1]-c.coord[j])
    def check(self,q,rad=None,details=False):
        """Retain bare HY+output disc, independently add all side tool solids. rad is joint half-width in radians."""
        q=np.atleast_2d(q);n=len(q)
        if rad is None:rad=np.zeros_like(q)
        if n>4096:return np.vstack([self.check(q[k],rad[k],True) for k in h.chunks(n,4096)]) if details else np.concatenate([self.check(q[k],rad[k]) for k in h.chunks(n,4096)])
        arm=re.intervals(q,rad,2)
        R,d,o,a=re.fk(q);E=re.frames(R,d);G=rad@self.cap+.00005
        z=o[4,:,2];v=E[6][:,2,:]
        # Exact support of each tool box along world vertical, minus interval bound.
        H=(z[:,None]+v@self.box.mean(1).T-abs(v)@((self.box[:,1]-self.box[:,0])*.5).T).min(1)-G
        items=[];sc.against_base(self.node,R,d,E,np.arange(n),items,G)
        base=np.zeros(n,bool);hit=base.copy()
        for i,idx in items:base[idx]=True
        for i in [1,2,3,4]:
            M=re.T(E[i])@E[6]
            P=re.mv(re.T(E[i]),d[6]-d[i]);cand=[]
            sc.refine(sc.roots[i],self.node,M,P,np.arange(n),cand,rad[:,i:]@self.cap[i:]+.00005)
            for _,_,idx in cand:hit[idx]=True
        flags=np.array([arm,H<=0,base,hit]).T
        return np.column_stack([flags,H]) if details else ~flags.any(1)
    def pos(self,q):
        O,U,F=h.xyz(q)
        return O[:,4]+self.L*F[:,:,0]-self.h*F[:,:,2],F
    def solve(self,p,F,seed=h.HOME):
        # Equivalent virtual TCP for the original analytical solver
        return ik(p-(self.L-141)*F[:,0]+self.h*F[:,2],F,seed,1)
    def J(self,q):
        O,U,F=h.xyz(q)
        p=O[:,4]+self.L*F[:,:,0]-self.h*F[:,:,2]
        return np.concatenate([np.cross(U,p[:,None]-O)/250,U],axis=2).transpose(0,2,1)
    def stats(self,q):
        s=h.sv(self.J(q))
        return np.column_stack((s[:,-1],h.cond(s),s.prod(1)))
    def links(self,load=1.,servo=1.):
        # AT2020 mass fixed. Share remaining budget among mount, bracket and short connector.
        rem=load-.345;assert rem>0
        X,Y,Z=self.F.T;W=self.W/1000;P=W+X*(self.L/1000);up=-Z
        def disk(m,p,u,r,l):return dyn_cyl(m,p,u,2*r/1000,l/1000)
        dyn_cyl=old.old.cylinder
        mic=disk(.345,P+self.h*.001*up,up,26,162)
        holder=disk(.64*rem,P,up,self.rad,64)
        plug=disk(.12*rem,P-(self.bottom+self.xlr/2)*.001*up,up,16,self.xlr)
        arm=disk(.24*rem,W+self.box[0,:,0].mean()*.001*X,X,14,self.box[0,1,0]-76)
        return rods(servo)+[dyn.combine([mic,holder,arm,plug])]
def near(m,p,angles,seed=None):
    P=np.broadcast_to(p,(len(angles),3));F=rot(angles);q=[]
    for x,r in zip(P,F):
        sols=m.solve(x,r)
        if len(sols)==0:return None
        if seed is None:
            seed=sols[np.argmin(abs(sols[:,3])+abs(sols[:,5]))]
        a=sols[np.argmin(norm(sols-seed))]
        if max(abs(a-seed))>12:return None
        q.append(a);seed=a
    q=np.array(q);q[abs(q)<1.e-8]=0
    return q
if __name__=='__main__':
    m=Mount();print(m.box,m.back5)
    for az in [-30,-60]:
        p=seq(300,300,az)
        for g in (0,20,30,45):
            q=near(m,p,az+np.linspace(-g,g,181))
            if q is None:print(az,g,'break');continue
            print(az,g,margin(q).min(),m.check(q,details=True).sum(0)[:4],m.stats(q)[:,1].max(),q[[0,-1]].round(1))
    print(m.links()[-1])
