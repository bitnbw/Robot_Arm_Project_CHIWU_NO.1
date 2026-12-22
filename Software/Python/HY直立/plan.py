from upright import *
def curve(m,p0,p1,a,b,n=360):
    t=np.linspace(0,1,n+1)
    return near(m,p0+t[:,None]*(p1-p0),a+(b-a)*t)
def screen_path(m,q,p0,p1,a,b,n=1440):
    sp=spline(q)
    assert n%(len(q)-1)==0
    t=np.linspace(0.,1.,n+1);x=t[:-1];y=t[1:]
    C,R=env(sp,x,y);RR=np.radians(R)
    md=(np.minimum(C-lo,hi-C)-R).min(0)
    d=m.check(C,RR,True);passed=not d[:,:4].any() and md.min()>=-1e-7
    # Spectral perturbation on a joint box, translation includes the lateral TCP offset.
    dr=RR.cumsum(1);G=np.zeros_like(dr)
    spans=[(h.A,2),(h.B,3),(m.L,5),(m.h,6)]
    for L,k in spans:G[:,:k]+=L*dr[:,k-1:k]/250
    eps=np.sqrt((G*G).sum(1)+(dr[:,:-1]**2).sum(1))
    v=h.sv(m.J(C));lower=v[:,-1]-eps
    bound=np.inf if lower.min()<=0 else max((v[:,0]+eps)/lower)
    qq=sp(t);p,F=m.pos(qq);K=m.stats(qq)
    err=norm(p-(p0+t[:,None]*(p1-p0)))
    ang=incl(F);angle=rxerr(F,rot(a+(b-a)*t))
    # Convex control polygon upper bounds for first and second derivatives of q.
    v=np.maximum.reduce([abs(sp(x,1)),abs(sp(y,1)),abs(sp(x,1)+.5/n*sp(x,2))])
    acc=np.maximum(abs(sp(x,2)),abs(sp(y,2)))
    s=np.radians(v).cumsum(1);g=np.radians(acc).cumsum(1)
    dd=g+s*s
    pmax=err.max()+sum(L*dd[:,k-1] for L,k in spans).max()/(8*n*n)
    zchord=norm(F[:,:,2]+[0,0,1]).max()+dd[:,-1].max()/(8*n*n)
    zmax=np.degrees(2*np.arcsin(min(1.,zchord/2)))
    return [int(passed),md.min(),d[:,4].min(),lower.min(),bound,pmax,zmax,err.max(),ang.max(),np.degrees(angle.max()),K[:,1].max(),*md]
HEAD='区间通过 最小余量deg 工具离桌下界mm σ下界 κ上界 位置偏差上界mm 偏离铅垂上界deg 采样位置偏差mm 采样倾角deg 采样姿态差deg 采样最大κ J1余量 J2余量 J3余量 J4余量 J5余量 J6余量'
def laws(sp):
    rates=[]
    for mode,b,w in [('Q',0,0),('S',0,0),('W',.50,.12),('W',.50,.24),('W',.50,.36),('W',.44,.24),('W',.56,.24)]:
        bb=cap(sp,mode,b,w);T,k,i=duration(bb)
        lim=bb/T**np.arange(1,4)[:,None]
        rates.append([T,mode,b,w,k,i,*np.max(lim/CAP,axis=1)])
    return rates
def track(sp,params,ms=1):
    T,mode,b,w=params[:4];t=np.linspace(0,T,round(T*1000/ms)+1)
    s,q,v,a,j=sample(sp,t/T,mode,b,w,T)
    assert all((abs(mat)<=lim+1e-6).all() for mat,lim in zip((v,a,j),CAP))
    return np.column_stack([t,q,v,a,j])
def grid():
    m=Mount();links=m.links();rows=[];qgrid={}
    for r in range(260,331,10):
        for z in range(200,351,10):
            p=seq(r,z,-60)
            qr=m.solve(p,rot(-60))
            if len(qr)==0:
                rows.append([r,z,0,0,0]+['']*25);continue
            q=curve(m,p,p,-105,-15,180)
            if q is None:rows.append([r,z,1,0,0]+['']*25);continue
            chk=screen_path(m,q,p,p,-105,-15,1440)
            sp=spline(q)
            # Same speed law for comparing the full grid.
            par=min(laws_grid(sp));d=track(sp,par,2)
            tau=old.solve(links,d[:,1:7],d[:,7:13],d[:,13:19])['tau']
            ok=int(chk[0] and chk[1]>=5 and chk[4]<=30 and chk[6]<.01)
            rows.append([r,z,1,1,ok,*chk,par[0],par[1],*peak(tau)])
            qgrid[f'p{r}_{z}']=q
        print('grid',r,flush=True)
    write('直立128点连续复算.csv','R Z 正向有解 连续选支 通过推荐筛选 '+HEAD+' 时长s 时间律 J1峰值 J2峰值 J3峰值 J4峰值 J5峰值 J6峰值',rows)
    np.savez_compressed(DIR/'grid.npz',**qgrid)
    vals=np.array([r[2:5] for r in rows])
    d=np.array([r[5:23] for r in rows if r[3]])
    print('GRID',vals.sum(0),d[:,0].sum(),d.min(0),d.max(0))
    print('good matrix',vals[:,2].reshape(8,16))
def laws_grid(sp):
    out=[]
    for mode,b,w in [('S',0,0),('W',.5,.24)]:
        T,_,_=duration(cap(sp,mode,b,w,2048));out.append([T,mode,b,w])
    return out
def run():
    m=Mount();p0=seq(300,300,-60);p1=seq(330,240,-85);p2=seq(300,350,-60);p3=seq(300,300,-30)
    targets={'pan':(p0,p0,-105,-15),'left':(p0,p0,-60,-105),'right':(p0,p0,-60,-15),'move':(p0,p1,-60,-60),'lift':(p0,p2,-60,-60),'original':(p3,p3,-50,-10)}
    tracks={};rows=[];tim=[];chosen={};qs={}
    for key,data in targets.items():
        q=curve(m,*data)
        assert q is not None,key
        for k,Q in [(key,q)]+([('joint_'+key,q[[0,-1]])] if key in ('pan','move') else []):
            checks=screen_path(m,Q,*data,n=5760);rows.append([k,*checks])
            print(k,np.round(checks,6),flush=True)
            if k.startswith('joint_'):continue
            assert checks[0] and checks[1]>=5 and checks[4]<=30 and checks[6]<.001
            sp=spline(Q);pars=laws(sp);choice=min(pars);qs[k]=Q
            tracks[k]=track(sp,choice)
            chosen[k]=choice;tim.extend([[k,*v,int(v==choice)] for v in pars])
            print('selected',choice,flush=True)
    write('连续路径复核.csv','路径 '+HEAD,rows)
    write('定时比较.csv','路径 时间s 时间律 b w 主约束 约束轴 速度上界比 加速度上界比 加加速度上界比 选中',tim)
    np.savez(DIR/'knots.npz',**qs)
    (DIR/'choice.json').write_text(json.dumps(chosen,ensure_ascii=False,default=int),encoding='utf8')
    series=[];pieces=[];t0=0
    for k,sign,hold in [('move',1,0),('pause',0,1),('move',-1,0),('lift',1,0),('pause',0,.5),('lift',-1,0),('left',1,0),('pan',1,0),('right',-1,0)]:
        if sign:
            d=tracks[k][::sign].copy()
            if sign<0:d[:,0]=d[0,0]-d[:,0];d[:,7:13]*=-1;d[:,19:25]*=-1
        else:
            d=np.tile(series[-1][-1],(round(hold*1000)+1,1));d[:,0]=np.linspace(0,hold,len(d));d[:,7:]=0
        if series:
            assert abs(series[-1][-1,1:19]-d[0,1:19]).max()<1e-6
            series[-1]=series[-1][:-1]
        d[:,0]+=t0;pieces.append([k,sign,t0,d[-1,0]]);t0=d[-1,0];series.append(d)
    tracks['cycle']=np.vstack(series)
    assert abs(tracks['cycle'][0,1:19]-tracks['cycle'][-1,1:19]).max()<1.e-6
    write('循环分段.csv','路径 方向 开始s 结束s',pieces)
    np.savez_compressed(DIR/'motions.npz',**tracks)
    print('cycle',t0)
if __name__=='__main__':run()
