"""Certify synchronous interpolation for one witness per polar cell. Rotation of entire arm about J1 is free under axisymmetric outer base bound."""
from sample6 import *
def make_levers():
    rr=np.zeros((9,6))
    for k in range(2,9):
        l=min(6,k);b=parts0[k]
        # Full distance from last pivot, plus inter-pivot distances. This bounds angular speed even away from home.
        rr[k,l-1]=max(norm(db['h'+str(i)]-coord[l-1]).max() for i in b)+.1
        for j in range(l-2,0,-1):rr[k,j]=rr[k,j+1]+norm(coord[j+1]-coord[j])
    return rr
levers=make_levers()
def intervals(q,rad,scenario,margin=0.):
    # Upper displacement measured in each reference link. Include cylinders in all angular sweeps.
    R,d,o,a=fk(q);E=frames(R,d)
    fail=np.zeros(len(q),bool)
    tool=L[scenario]
    for j in [2,3,4,5,tool]:
        lim=rad@levers[j]+.00005+margin
        fail|=floor_height(j,R,d,E)<=lim
        items=[];against_base(roots[j],R,d,E,np.arange(len(q)),items,lim)
        for _,k in items:fail[k]=True
        for i in range(1,min(6,j)-1):
            guard=rad[:,i:]@levers[j,i:]+.00005+margin
            for _,_,k in pairs_for(i,j,R,d,E,guard):fail[k]=True
    return fail
def direct(q,scenario,margin=0.,start=home):
    q=np.atleast_2d(q)
    start=np.broadcast_to(start,q.shape)
    diff=q-start
    # Start with 32 subintervals. Subdivide only those with no separating certificate.
    passed=np.ones(len(q),bool);steps=np.zeros(len(q),int)
    for outer in batch(np.arange(len(q)),350):
        unit=32
        who=np.repeat(outer,unit);s=np.tile(np.arange(unit),len(outer))
        while len(who):
            left=[]
            for rows in batch(np.arange(len(who)),18000):
                k=who[rows];t=(s[rows]+.5)/unit
                w=intervals(start[k]+diff[k]*t[:,None],abs(np.radians(diff[k]))*(.5/unit),scenario,margin)
                left.append(rows[w])
            left=np.concatenate(left)
            np.maximum.at(steps,who,unit)
            if len(left)==0:break
            k=who[left]
            if unit>=512:
                passed[k]=False;break
            # If a zero-width check cannot certify the midpoint, don't claim this path.
            _,first=np.unique(k,return_index=True)
            sel=k[first];tt=(s[left[first]]+.5)/unit
            w=intervals(start[sel]+diff[sel]*tt[:,None],np.zeros((len(sel),6)),scenario,margin)
            passed[sel[w]]=False
            left=left[passed[k]]
            who=np.repeat(who[left],2);s=np.repeat(s[left]*2,2)+np.tile([0,1],len(left))
            unit*=2
    return passed,steps
def load_samples():
    return np.load(out/'data.npy',mmap_mode='r'),np.load(out/'az.npy'),sample(20)
def polar(m,sz=10):
    return (m[:,0]//sz).astype(int)*1000+(m[:,1]//sz).astype(int)+100
def reps(q,m,u,eligible):
    bins=polar(m)
    # prefer options near the home angles and away from floor; yaw can be adjusted freely
    score=np.sum(((q[:,1:]-home[1:])/[115,120,200,130,180])**2,axis=1)+np.maximum(0.,(35.-m[:,3])/35.)**2
    sub=np.flatnonzero(eligible);idx=sub[np.argsort(score[sub])]
    _,first=np.unique(bins[idx],return_index=True)
    return idx[first]
def survey():
    M,u,q=load_samples()
    for c in [1,2,0]:
        m=M[c];bins=polar(m)
        pool=m[:,4]==0;goal=np.unique(bins[pool])
        indices={};remaining=pool.copy()
        t=time.time()
        for it in range(3):
            k=reps(q,m,u,remaining)
            if not len(k):break
            passed,steps=direct(q[k],c)
            for i,yes,depth in zip(k,passed,steps):
                if yes or bins[i] not in indices:indices[bins[i]]=[i,int(yes),depth]
            remaining[k]=False;remaining[np.isin(bins,bins[k[passed]])]=False
            print(names[c],it,len(k),passed.sum(),time.time()-t,flush=True)
            assert len(goal)==len(indices)
            np.save(out/('witness%d.npy'%c),np.array([[k,*indices[k]] for k in sorted(indices)],int))
if __name__=='__main__':survey()
