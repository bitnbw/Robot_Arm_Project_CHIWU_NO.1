from ik import *
sys.path.insert(0,str(h.WS))
import reach as re
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
def yaw(d):
    c,s=math.cos(math.radians(d)),math.sin(math.radians(d))
    return np.array([[c,-s,0],[s,c,0],[0,0,1.]])
AZ=yaw(-30)
P0=AZ@[300,0,300];P1=yaw(-55)@[330,0,240]
F0=AZ@np.diag([1.,-1.,-1.])
Q0=ik(P0,F0)[np.argmin(abs(ik(P0,F0)[:,3]))];Q0[abs(Q0)<1e-9]=0
NAMES={'flat':'平面俯转','tilt':'侧偏俯转','room':'留量俯转','line':'保姿直线','joint':'关节直达','swing':'两端直达'}
# swing = same endpoints as pivot but joint path. joint = same endpoints as line.
def targets(key,s):
    s=np.atleast_1d(s)
    if key in ('line','joint'):return P0+(P1-P0)*s[:,None],np.tile(F0,(len(s),1,1))
    t=s*pi/2;g=0.*s if key in ('flat','swing') else np.radians(14.)*np.sin(2*t)
    if key=='room':
        u=np.maximum(0.,2*s-1);g+=np.radians(10.)*(10*u**3-15*u**4+6*u**5)
    c,b=np.cos(t),np.sin(t);j,k=np.cos(g),np.sin(g)
    X=np.stack([c*j,k,-b*j],1);Y=np.stack([c*k,-j,-b*k],1)
    return np.tile(P0,(len(s),1)),AZ@np.stack([X,Y,np.cross(X,Y)],2)
def margin(q):return np.minimum(q-lo,hi-q).min(-1)
def stages(key,n=360):
    p,R=targets(key,np.linspace(0,1,n+1))
    sets=[ik(x,f,Q0) for x,f in zip(p,R)]
    assert min(map(len,sets))>0
    allq=np.vstack(sets);allq[abs(allq)<1e-8]=0
    ok=re.outputs(allq)[0][1,:,4]==0;sing=h.sv(h.J(allq));k=h.cond(sing)
    # Node cost for a uniform path grid. The planar branch is allowed to traverse the exact wrist singularity.
    node=.16*np.minimum(k/30,3)**2+(.8/(1+margin(allq)/5))**2
    node[~ok]=np.inf
    layers=[];i=0
    for a in sets:
        j=i+len(a);layers.append((allq[i:j],node[i:j],k[i:j],ok[i:j]));i=j
    prev=Q0[None,:];cost=np.zeros(1);back=[]
    for j,(q,v,_,_) in enumerate(layers):
        dist=abs(q[:,None,:]-prev)
        E=cost[None,:]+np.sum(dist**2,axis=2)+v[:,None]
        E[dist.max(2)>8]=np.inf
        back.append(E.argmin(1));cost=E.min(1);prev=q
        if not np.isfinite(cost).any():raise ValueError((key,j,'no continuous branch'))
    sel=[];index=cost.argmin()
    for m in back[::-1]:sel.append(index);index=m[index]
    sel=sel[::-1];ans=np.array([a[0][j] for a,j in zip(layers,sel)])
    assert np.allclose(ans[0],Q0)
    rows=[[key,i,j,int(j==u),int(ok[j]),k[j],margin(a),*a] for i,((q,v,k,ok),u) in enumerate(zip(layers,sel)) for j,a in enumerate(q)]
    return ans,rows
def spline(q):
    return CubicSpline(np.linspace(0,1,len(q)),q)
def env(sp,x,y):
    # Cubic Bezier hull for each polynomial subinterval. x,y arrays; no interior knots.
    a=sp(x);b=sp(y);d=(y-x)[:,None]/3
    v=np.stack((a,a+d*sp(x,1),b-d*sp(y,1),b))
    low=v.min(0);high=v.max(0)
    return (high+low)/2,(high-low)/2
def verify_path(key,sp,n=2880,geometry=True):
    x=np.arange(n)/n;y=(np.arange(n)+1)/n
    assert n%(len(sp.x)-1)==0
    q,r=env(sp,x,y);d=np.radians(r);m=(np.minimum(q-lo,hi-q)-r).min(0)
    assert m.min()>=-1e-7,(key,m)
    if geometry:
        # same interval OBB checks as HY workspace, using Bezier joint ranges instead of chord-only sweeps
        fail=re.intervals(q,d,1)
        assert not fail.any(),(key,np.sum(fail))
    dr=d.cumsum(1);size=np.zeros_like(dr)
    for k,L in [(2,A),(3,B),(5,141.)]:size[:,:k]+=L*dr[:,k-1:k]/h.LC
    eps=np.sqrt((size**2).sum(1)+(dr[:,:-1]**2).sum(1))
    sv=h.sv(h.J(q));lower=sv[:,-1]-eps
    bound=np.inf if lower.min()<=0 else max((sv[:,0]+eps)/lower)
    qmin=(q-r).min(0);qmax=(q+r).max(0)
    assert qmin[2]>0
    # rho interval cannot vanish
    f=h.factors(q);assert (f[:,0]+A*d[:,1]+B*(d[:,1]+d[:,2])<0).all()
    if key in ('flat','swing'):
        assert (sp(x,1)[:,4]<0).all()
        # Exact derivative quadratic control hull certifies monotonicity.
        assert (sp(x,1)[:,4]+.5/n*sp(x,2)[:,4]<0).all()
        root=brentq(lambda t:sp(t)[4]+h.DELTA,0,1)
    else:
        root=-1;assert qmin[4]+h.DELTA>0 and lower.min()>0
    s=np.linspace(0,1,14401);a=sp(s);p,F=pose(a);goal,RF=targets(key,s)
    er=np.linalg.norm(p-goal,axis=1);ang=np.degrees(rxerr(F,RF));K=h.stats(a)
    # General interpolation error bound from endpoint residual + sup |p''|/8 per subinterval.
    vel=np.maximum.reduce([abs(sp(x,1)),abs(sp(y,1)),abs(sp(x,1)+.5/n*sp(x,2))])
    acc=np.maximum(abs(sp(x,2)),abs(sp(y,2)))
    v=np.radians(vel).cumsum(1);a2=np.radians(acc).cumsum(1)
    cap=sum(L*(v[:,k-1]**2+a2[:,k-1]) for L,k in [(A,2),(B,3),(141,5)])
    cp=pose(sp(np.linspace(0,1,n+1)))[0];refs=targets(key,np.linspace(0,1,n+1))[0]
    p_bound=np.max(np.linalg.norm(cp-refs,axis=1))+max(cap)/(8*n*n)
    assert er.max()<p_bound+1.e-9
    return [key,n,int(geometry),*m,er.max(),p_bound,ang.max(),root,0 if root>=0 else K[:,0].min(),np.inf if root>=0 else K[:,2].max(),max(0,lower.min()),bound]
def roots_demo(paths):
    rows=[]
    sp=spline(paths['flat']);t=brentq(lambda t:sp(t)[4]+h.DELTA,0,1)
    for v in [-1,-.1,-.01,0,.01,.1,1]:
        q=sp(t+v/90);M=h.J(q)[0]
        for title,w in [('横向10mm每秒',np.r_[AZ[:,1]*10/h.LC,[0]*3]),('定点俯转15度每秒',np.r_[[0]*3,AZ[:,1]*math.radians(15)])]:
            x=np.linalg.pinv(M,rcond=1e-10)@w
            y,lam,s,r=dls(M,w)
            for how,z,ll in [('SVD伪逆',x,0),('阻尼',y,lam)]:
                e=M@z-w;rows.append([v,title,how,s,ll,max(abs(np.degrees(z))),np.linalg.norm(e[:3])*h.LC,np.degrees(np.linalg.norm(e[3:]))])
    write('奇异邻域速度实验.csv','相对进度deg 任务 算法 最小奇异值 阻尼 峰值轴速deg_s 平移残差mm_s 角速残差deg_s',rows)
def go():
    paths={};nodes=[];out=[]
    for key in ('flat','tilt','room','line'):
        q,rows=stages(key);paths[key]=q;nodes+=rows
    for key,ref in [('joint','line'),('swing','flat')]:paths[key]=paths[ref][[0,-1]]
    for key,q in paths.items():
        out.append(verify_path(key,spline(q)))
        print(key,q[-1].round(3),np.round(out[-1][3:],7),flush=True)
    np.savez(ROOT/'curves.npz',**paths)
    write('逆解分支.csv','路径 节点 候选 取用 几何通过 κ 最小余量 J1 J2 J3 J4 J5 J6',nodes)
    write('路径复核.csv','路径 区间数 区间几何通过 J1余量 J2余量 J3余量 J4余量 J5余量 J6余量 最大位置偏差mm 位置偏差上界mm 最大姿态偏差deg 腕奇异进度或负一 最小σ 最大κ 连续σ下界 连续κ上界',out)
    roots_demo(paths)
if __name__=='__main__':go()
