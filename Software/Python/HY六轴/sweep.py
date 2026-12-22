"""Conservative interval sweep. Each interval is cleared by projection/distance,
witnessed by surface contact, or retained as unresolved. Angles are in degrees."""
from geometry import *
import time
pairs=[(172,191),(177,191),(178,191),(179,191),(10,97),(149,95),(149,100),(152,225),(152,258),(152,261),(211,226),(211,324),(401,225),(401,255)]+[(282,k) for k in [1,3,4,5,6,150,337]]+[(403,29),(404,87),(36,900)]
excluded=set(pairs)
def lower_radius(v,p,u):
    # Every point of a triangle lies within its vertex-centred enclosing ball
    w=(v-p).reshape(-1,3,3); w=w-((w@u)[:,:,None]*u)
    c=w.mean(1)
    d=np.linalg.norm(c,axis=1)-np.linalg.norm(w-c[:,None,:],axis=2).max(1)
    return max(0,d.min()-1.e-6)
def getmins():
 path=Path('rmin.npy')
 if path.exists():return np.load(path)
 r=np.zeros_like(rmax)
 for k,(i,l) in enumerate(zip(ix,groups)):
    v=triangles(i)
    for j in [l-1,l]:
        if 0<=j<6:r[k,j]=lower_radius(v,coord[j],dirs[j])
 np.save(path,r)
 return r
rmin=getmins()
def prep():
 a=groups[ii];b=groups[jj];axis=a
 axial=np.maximum(axmin[ii,axis]-axmax[jj,axis],axmin[jj,axis]-axmax[ii,axis])
 radial=np.maximum(rmin[ii,axis]-rmax[jj,axis],rmin[jj,axis]-rmax[ii,axis])
 far=((a+1)==b)&(np.maximum(axial,radial)>.00001)
 # centreline radii used as upper bounds on angular travel including upstream offsets
 rr=np.zeros((N,6))
 for l in range(1,7):
    sel=groups==l;rr[sel,l-1]=rmax[sel,l-1]+1e-6
    for k in range(l-2,-1,-1):
        if k==l-2:
            rr[sel,k]=np.linalg.norm(mid[sel]-coord[l-1],axis=1)+np.linalg.norm(half[sel],axis=1)+np.linalg.norm(coord[l-1]-coord[k])
        else:rr[sel,k]=rr[sel,k+1]+np.linalg.norm(coord[k+1]-coord[k])
 dist=rr[jj]*(np.arange(6)>=a[:,None])
 init=np.array([(ix[u],ix[v]) not in excluded for u,v in zip(ii,jj)])
 return np.flatnonzero(init&~far),dist
valid,coeff=prep()
def active(scope):
 # 0 nominal microphone envelope, 1 lateral alternative, 2 CAD only
 skip=[[902],[901],[901,902,903]][scope]
 return valid[~np.isin([ix[i] for i in jj[valid]],skip)&~np.isin([ix[i] for i in ii[valid]],skip)]
def key(n):return ix[ii[n]],ix[jj[n]]
def sweep(start,end,sel,step=.12,stop=False):
    # certify linear, synchronous interpolation. No interpolation of triangle vertices.
    delta=np.asarray(end)-start
    span=max(abs(delta))
    sel=sel[(coeff[sel]@np.abs(delta))>1e-9]
    cap=coeff@np.radians(np.abs(delta))
    records=[];calls=0;visits=0
    def check(lo,hi,ind):
        nonlocal calls,visits
        if len(ind)==0:return
        visits+=1;midpoint=(lo+hi)/2
        R,d,c,h,_,_=objects(start+midpoint*delta)
        travel=cap[ind]*((hi-lo)/2)+.00001
        near=nearby(c,h,ii[ind],jj[ind],travel)
        ind=ind[near];travel=travel[near]
        if not len(ind):return
        rem=[];short=(hi-lo)*span<=step
        for n,w in zip(ind,travel):
            i,j=key(n)
            if not short and w>8:rem.append(n);continue
            dist=distance(i,j,R,d);calls+=1
            if dist<=w:
                if short:records.append((lo,hi,i,j,dist,w))
                else:rem.append(n)
        if rem:
            rem=np.asarray(rem)
            check(lo,midpoint,rem)
            if not(stop and any(r[4]<1e-5 for r in records)):check(midpoint,hi,rem)
    check(0.,1.,sel)
    return records,calls,visits
def evaluate(q,sel):
    R,d,c,h,_,_=objects(q);n=sel[nearby(c,h,ii[sel],jj[sel],0.00001)]
    return [key(k) for k in n if distance(*key(k),R,d)<1.e-5]
def probe(q1,scope=0):
    start=time.time()
    sel=active(scope)
    res,count,n=sweep(home,q1,sel,step=.1,stop=True)
    print(q1,'first',res[:3],count,n,round(time.time()-start,2),flush=True)
if __name__=='__main__':
 print('cases',len(ii),len(valid),[(ix[i],ix[j]) for i,j in zip(ii[valid],jj[valid]) if groups[i]+1==groups[j] and np.linalg.norm(mid[i]-mid[j])<10][:15],flush=True)
 print('home',evaluate(home,active(0)))
 for i in range(6):
    for end in ([-180,180],[0,180],[-180,180],[-180,180],[-180,180],[-180,180])[i]:
        q=home.copy();q[i]=end;probe(q)
