"""Triangle geometry, rigid-group motion and conservative pair screening."""
from poses import *
import fcl
from functools import lru_cache
home=np.array([0.,23.,-23.,0.,0.,0.])
def cylinder(o,u,r,L,N=96):
    v=np.cross(u,Z if abs(u@Z)<.91 else Y);v/=np.linalg.norm(v)
    w=np.cross(u,v)
    k=np.arange(N)*2*np.pi/N
    a=o+r*(np.outer(np.cos(k),v)+np.outer(np.sin(k),w));b=a+u*L
    z=np.roll(a,-1,0);t=np.roll(b,-1,0)
    return np.vstack([np.stack(h,1) for h in [(a,z,b),(b,z,t),(a,np.tile(o,(N,1)),z),(b,t,np.tile(o+u*L,(N,1)))]]).reshape(-1,3)
def triangles(i):
 if i==900:return cylinder(coord[5]+dirs[5]*19,dirs[5],12,4)
 if i in [901,902]:return cylinder(coord[5]+dirs[5]*23+dirs[4]*(50 if i==902 else 0),dirs[5],45.03,130)
 if i==903:
    plane=P(291)-22*dirs[3]
    return cylinder(plane-55.5*dirs[3],dirs[3],26.52,55.5)
 return mesh(i)
def group(i):return 6 if i in (900,901,902) else 3 if i==903 else grp(i)
def label(i):return {900:'J6输出参考盘',901:'同轴话筒包络',902:'偏心50话筒包络',903:'J4伺服筒体包络'}.get(i) or g[i]['name'].split('/')[-1]
ix=sorted(ids+[900,901,902,903],key=group);N=len(ix)
which={k:i for i,k in enumerate(ix)}
groups=np.array(list(map(group,ix)))
# Store vertices in CAD world reference, no decimation.
@lru_cache(70)
def body(i):
 t=triangles(i)
 b=fcl.BVHModel()
 b.beginModel(len(t)//3,len(t));b.addSubModel(t,np.arange(len(t),dtype=np.int32).reshape(-1,3));b.endModel()
 return b
def bounds():
 cache=Path('boxes.npz')
 if cache.is_file():return list(np.load(cache).values())
 mid=[];half=[];ori=[];rmax=[];axmin=[];axmax=[]
 for i in ix:
    v=triangles(i);M=orient(900)[0] if i>=900 else A(i)
    w=v@M
    mid.append(M@((w.max(0)+w.min(0))/2));half.append(np.ptp(w,axis=0)/2);ori.append(M)
    r=[];lo=[];hi=[]
    for j in range(6):
        h=v-coord[j];zz=h@dirs[j]
        lo.append(zz.min());hi.append(zz.max())
        r.append(np.sqrt(np.max(np.einsum('ij,ij->i',h,h)-zz**2)))
    rmax.append(r);axmin.append(lo);axmax.append(hi)
 out=[np.array(q) for q in [mid,half,ori,rmax,axmin,axmax]]
 np.savez(cache,*out)
 return out
mid,half,ori,rmax,axmin,axmax=bounds()
ii,jj=np.where(groups[:,None]<groups[None,:])
def objects(q):
 R,d,j,a=kin(q)
 c=(R[groups]@mid[:,:,None])[:,:,0]+d[groups]
 h=(np.abs(R[groups]@ori)@half[:,:,None])[:,:,0]
 return R,d,c,h,j,a
def nearby(c,h,u,v,dist):
 return np.all(np.abs(c[u]-c[v])<=h[u]+h[v]+np.asarray(dist).reshape(-1,1),axis=1)
def distance(i,j,R,d,nearest=False):
 a,b=group(i),group(j)
 x=fcl.CollisionObject(body(i),fcl.Transform(R[a],d[a]))
 y=fcl.CollisionObject(body(j),fcl.Transform(R[b],d[b]))
 req=fcl.DistanceRequest(enable_nearest_points=nearest)
 res=fcl.DistanceResult()
 dist=fcl.distance(x,y,req,res)
 if nearest:return max(dist,0),res.nearest_points
 return max(0,dist)
def audit(q,fn):
 R,d,c,h,_,_=objects(q)
 near=nearby(c,h,ii,jj,0.5)
 items=[]
 for k,l in zip(ii[near],jj[near]):
    i,j=ix[k],ix[l];v=distance(i,j,R,d)
    if v<.501:items.append([i,j,group(i),group(j),label(i),label(j),v])
 save(fn,'A B 组A 组B 件A 件B 间距mm',items)
 print(fn,len(items),'of',near.sum(),[(a,b,round(v,3)) for a,b,*_,v in items][:100],flush=True)
if __name__=='__main__':
 audit(home,'home_pairs.csv')
 audit(-zero*sign,'source_pairs.csv')
