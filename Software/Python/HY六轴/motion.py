from sweep import *
trial=[home,np.array([12.,46,-15,12,31,18]),np.array([58.,55,-24,50,20,110]),np.array([70.,32,-26,25,8,135]),home]
def tablecheck(a,b,scope):
 # max joint contributions to height travel; axis 1 is vertical
 sel=np.flatnonzero((groups>0)&(~np.isin(ix,[[902],[901],[901,902,903]][scope])))
 cap=np.zeros(N)
 for k in sel:
    l=groups[k]
    if l<=1:continue
    reach=np.linalg.norm(mid[k]-coord[l-1])+np.linalg.norm(half[k])
    for j in reversed(range(1,l)):
        cap[k]+=abs(np.radians(b[j]-a[j]))*reach
        reach+=np.linalg.norm(coord[j]-coord[j-1])
 def check(t0,t1):
    t=(t0+t1)/2
    R,d,c,h,_,_=objects(a+(b-a)*t)
    z=c[:,2]-h[:,2]-cap*(t1-t0)/2
    if z[sel].min()>0:return z[sel].min()
    if t1-t0>.001:return min(check(t0,t),check(t,t1))
    for k in sel[z[sel]<=0]:
        v=triangles(ix[k]);l=groups[k];z[k]=(v@R[l,2]).min()+d[l,2]-cap[k]*(t1-t0)/2
    return z[sel].min()
 return check(0,1)
if __name__=='__main__':
 endpoints=[];report=[];res=[]
 for n,q in enumerate(trial):
    p=objects(q);o=p[4][5];u=p[5][5]
    endpoints.append([n,*q,*(o+88*u)])
    assert not evaluate(q,active(0)),(n,evaluate(q,active(0)))
 save("联动节点.csv","节点 J1 J2 J3 J4 J5 J6 包络中心X_mm Y_mm Z_mm",endpoints)
 for k,(a,b) in enumerate(zip(trial,trial[1:])):
    hits,count,n=sweep(a,b,active(0),step=.075)
    z=tablecheck(a,b,0)
    print(k,'counts',len(hits),count,n,'ground',z,'first',hits[:2],flush=True)
    report.append([k,k+1,n,count,len(hits),sum(r[4]<1e-5 for r in hits),z])
    save('连续联动.csv','起点 终点 区间数 距离查询数 未排除小区间对 含接触见证数 到桌面保守下界mm',report)
    for hit in hits:res.append([k,*hit])
 save('联动待查.csv','段 lo hi A B dist_mm bound_mm',res)
 for a in [0,1,2,3,4,5]:
    for e in [[-180,180],[23,157],[-32,153],[-180,180],[-128,94],[-180,180]][a]:
        q=home.copy();q[a]=e;print('table',a+1,e,tablecheck(home,q,0),flush=True)
