"""Conservative batch separation of non-adjacent CAD groups, independent of J1.
Returns possible overlaps, not assertions of penetration."""
from space import *
ALL=[(i,j) for j in range(3,9) for i in range(1,min(6,j)-1)]
# J1 base axisymmetric outer cover from radial extrema of CAD
tiers=[(132.,10.001),(75.01,75.001),(50.01,116.61)]
for k in groupset[0]:
    assert any(axmax[k,0]<=h and rmax[k,0]<=r for r,h in tiers)
class Node:
    def __init__(self,l,ids):
        self.l=l;self.ids=ids;self.sub=[]
        self.p,self.h=obb(ids,F[l])
        self.local=F[l].T@self.p
        if len(ids)>1:
            v=np.array([db['b'+str(i)].mean(axis=0) for i in ids])
            # Split by centre, preserving separate plates and through-rods.
            a=np.argmax(np.ptp(v,axis=0))
            perm=np.argsort(v[:,a])
            k=len(ids)//2
            self.sub=[Node(l,[ids[x] for x in p]) for p in [perm[:k],perm[k:]]]
roots={k:Node(min(k,6),v) for k,v in parts0.items()}
def refine(a,b,mat,pos,idx,store,guard=0.):
    if not len(idx):return
    M=mat[idx];D=pos[idx]+M@b.local-a.local
    X=np.abs(M)
    G=guard[idx,None] if np.ndim(guard) else guard
    keep=np.all(np.abs(D)<=a.h+X@b.h+G,axis=1)&np.all(np.abs(mv(T(M),D))<=b.h+T(X)@a.h+G,axis=1)
    keepidx=idx[keep]
    if not len(keepidx):return
    if not a.sub and not b.sub:
        # Remaining nine cross-product axes.
        M=M[keep];X=X[keep];D=D[keep]
        m=np.ones(len(D),bool)
        for i in range(3):
            u=(i+1)%3;v=(i+2)%3
            A=np.abs(D[:,v,None]*M[:,u]-D[:,u,None]*M[:,v])
            rhs=a.h[u]*X[:,v]+a.h[v]*X[:,u]+(guard[keepidx,None] if np.ndim(guard) else guard)+.000001
            for j in range(3):
                r=(j+1)%3;s=(j+2)%3
                m&=A[:,j]<=rhs[:,j]+b.h[r]*X[:,i,s]+b.h[s]*X[:,i,r]
        if m.any():store.append((a.ids[0],b.ids[0],keepidx[m]))
        return
    if not b.sub or (a.sub and sum(a.h)>sum(b.h)):
        for sub in a.sub:refine(sub,b,mat,pos,keepidx,store,guard)
    else:
        for sub in b.sub:refine(a,sub,mat,pos,keepidx,store,guard)
def pairs_for(i,j,R,d,E,guard=0.):
    b=min(6,j);a=roots[i];f=roots[j]
    m=T(E[i])@E[b]
    p=mv(T(E[i]),d[b]-d[i])
    items=[];refine(a,f,m,p,np.arange(len(p)),items,guard)
    return items
def against_base(node,R,d,E,idx,found,guard=0.):
    if not len(idx):return
    l=node.l;A=E[l][idx]
    c=R[l][idx]@node.p+d[l][idx]
    z=c[:,2]-np.abs(A[:,2,:])@node.h
    G=guard[idx] if np.ndim(guard) else guard
    ok=z<=tiers[-1][1]+G
    if not ok.any():return
    rad=norm(c[:,:2])
    n=c[:,:2]/np.maximum(1.e-12,rad[:,None])
    rl=rad-np.abs(mv(T(A[:,:2,:]),n))@node.h
    ix2=idx[np.logical_or.reduce([(z<=h+G)&(rl<=r+G) for r,h in tiers])]
    if node.sub:
        for sn in node.sub:against_base(sn,R,d,E,ix2,found,guard)
    elif len(ix2):found.append((node.ids[0],ix2))
def floor_height(j,R,d,E):
    # minimum of exact support over hull vertices for g1..5, circumscribing cylinders for output and tool
    l=min(6,j)
    if l==6:
        z=E[6][:,2,0];rad=np.sqrt(np.maximum(0.,1.-z*z))
        marker=(R[6]@coord[5]+d[6])[:,2]+21*z-2*abs(z)-12*rad
        if j==8:return marker
        tool=(R[6]@coord[5]+d[6])[:,2]+88*z-65*abs(z)-45.03*rad
        if j==7:tool+=50*E[6][:,2,1]
        return np.minimum(marker,tool)
    g=db['g'+str(l)]
    p=R[l][:,2,:]
    return np.concatenate([(g@u.T).min(0) for u in batch(p,768)])+d[l][:,2]
def analyse(q,details=False):
    R,d,o,a=fk(q);E=frames(R,d)
    labels=np.zeros((len(q),9),np.uint8);Z=np.full((len(q),9),1e4)
    prox=[]
    for l in range(1,9):
        Z[:,l]=floor_height(l,R,d,E)
        if l>=2:
            items=[];against_base(roots[l],R,d,E,np.arange(len(q)),items)
            for i,idx in items:labels[idx,l]|=2
    for i,j in ALL:
        items=pairs_for(i,j,R,d,E)
        for p,r,k in items:
            labels[k,j]|=4 if j<6 else 8
            if details:prox.append((p,r,k))
    return labels,Z,prox,o,a,R,d
if __name__=='__main__':
    q=sample(14);s=time.time()
    flags,z,proxies,*_=analyse(q,True)
    print('elapsed',time.time()-s)
    import collections
    for j in range(1,9):print(j,np.unique(flags[:,j],return_counts=True),z[:,j].min(),np.sum(z[:,j]<=0))
    print(sum(len(k) for a,b,k in proxies),sorted([(len(k),a,b) for a,b,k in proxies],reverse=True)[:30])
    print('home',analyse(np.array([home]))[0])
