from upright import *
def batch(m,cells,az=-60):
    q=[];indices=[]
    rots={g:rot(az+g) for g in set(v[2] for v in cells)}
    for i,(r,z,g) in enumerate(cells):
        a=m.solve(seq(r,z,az),rots[g])
        if len(a):q.extend(a);indices.extend([i]*len(a))
    q=np.array(q);idx=np.array(indices);n=len(cells)
    rows=np.zeros((n,12));rows[:,0]=np.bincount(idx,minlength=n)
    detail=m.check(q,details=True);ok=detail[:,:4].sum(1)==0
    rows[:,1]=np.bincount(idx[ok],minlength=n)
    k=m.stats(q)[:,1];u=margin(q)
    good=ok&(k<=30)&(u>=5);rows[:,2]=np.bincount(idx[good],minlength=n)
    order=np.lexsort((k,-u,~good,~ok,idx))
    keys,first=np.unique(idx[order],return_index=True)
    best=order[first]
    rows[keys,3:]=np.column_stack([u,k,detail[:,4],q])[best]
    return rows
def run():
    m=Mount()
    cells=[(r,z,g) for r in range(10,641,10) for z in range(150,831,10) for g in range(-180,180,15)]
    b=batch(m,cells);print('total',len(cells),(b[:,:3]>0).sum(0),flush=True)
    rows=[];vv=[]
    for (r,z,g),d in zip(cells,b):
        if d[0]>0:vv.append([r,z,g,*d])
    write('直立逆解代表.csv','R Z 相对水平角deg 解数 通过数 筛选数 余量deg κ 工具离桌mm J1 J2 J3 J4 J5 J6',vv)
    for j,(r,z,g) in enumerate(cells[::24]):
        v=b[j*24:j*24+24,:3]>0
        rows.append([r,z,*v.sum(0),*v[12].astype(int),*v[9:16].all(0).astype(int)])
    write('直立工作空间.csv','R Z 可达方向数 通过方向数 筛选方向数 径向可达 径向通过 径向筛选 正负45七向可达 正负45七向通过 正负45七向筛选',rows)
    G=np.array(rows)
    for p in range(2,11):
        v=G[G[:,p]>0]
        print(p,len(v),v[:,:2].min(0),v[:,:2].max(0),max(v[v[:,1]==300,0]),flush=True)
    # Discrete dimension study using the nominal mounting axis and 7 target directions.
    c0=[(r,z,g) for r in range(260,331,10) for z in range(200,351,10) for g in range(-45,46,15)]
    rows=[]
    for L,H,R in [(152,41,60),(162,41,60),(172,41,60),(182,41,60),(162,31,60),(162,51,60),(162,41,70),(162,41,50)]:
        m=Mount(L,H,R);v=batch(m,c0).reshape(128,7,-1)
        a=v[:,:,:3]>0
        rows.append([L,H,R,L-76-R,*a[:,3].sum(0),*a.all(1).sum(0)])
    write('尺寸敏感性.csv','腕心至环心 环面至机身中点 半径 盘外至外圈净跨 径向可达 径向通过 径向筛选 七向可达 七向通过 七向筛选',rows)
    print(rows)
if __name__=='__main__':run()
