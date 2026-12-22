from timing import *
import cad as c
import model as old
import dynamics as dyn
def bodies(mass=1.,servo=1.):
    # Reconstruct each actual part in HY saved frame using its own local properties.
    items=[]
    for j,n,m,cm,I in old.build(reach=.141)[1]:
        a=n.split()[0]
        if not a.isdigit():continue
        i=int(a)
        if i not in c.ids:raise ValueError(i)
        if c.grp(i)!=j:
            assert j==1 and c.grp(i)==0 and i in [157,167,169,170,171,172,179,183]
            j=0  # Fixed to HY base. Never add these eight parts to yaw inertia.
        r=c.A(i)@old.A(i).T
        items.append((j,n,m,c.P(i)/1000+r@(cm-old.P(i)),r@I@r.T))
    cyl=old.cylinder
    def add(j,n,*a):items.append((j,n,*cyl(*a)))
    p=c.coord/1000
    U=c.dirs
    add(0,'GO-M8010-6',.53,.034*c.Z,c.Z,.096,.0423)
    add(1,'DM-J6248P',.660,p[1],c.Y,.076,.0625)
    add(2,'DM-J4340',.362,p[2],c.Y,.057,.0533)
    for j,u,i in [(3,U[3],291),(4,-U[3],367),(5,U[5],62)]:
        L=.045 if j==5 else .0555
        plane=c.P(i)/1000+u*(.048 if j==5 else -.022)
        add(j,'servo',servo*(.35 if j==5 else .45),plane-u*L/2,u,.046,L)
        add(j,'harmonic',.085 if j==5 else .177,plane+u*(.022 if j==5 else .024),u,.031 if j==5 else .041,.031 if j==5 else .038)
    add(4,'belt',.08,p[4]-.060*U[3]+.035*U[4],U[3],.025,.12)
    add(6,'payload',mass,p[4]+.141*U[5],U[5],.090,.130)
    return [dyn.combine([(m,x,I) for j,n,m,x,I in items if j==i]) for i in range(1,7)]
AX=list(zip(c.coord*.001,c.dirs))
def solve(links,q,v=None,a=None):
    u=np.radians(c.zero+q*c.sign)
    out=dyn.solve(AX,links,u,None if v is None else np.radians(v*c.sign),None if a is None else np.radians(a*c.sign))
    out['tau']*=c.sign
    return out
def frames(key,sp,params,links,ms=1):
    T,mode,b,w=params;t=np.linspace(0,T,round(T*1000/ms)+1)
    s,q,v,a,j=sample(sp,t/T,mode,b,w,T)
    res=solve(links,q,v,a);G=solve(links,q)['tau'];tau=res['tau']
    e=res['kinetic']+res['potential'];power=(np.radians(v)*tau).sum(1)
    energy=abs(np.trapezoid(power,t)-(e[-1]-e[0]))
    err=np.max(abs(np.gradient(e,t,edge_order=2)-power))
    p,F=pose(q)
    R,d,o,u=re.fk(q)
    assert np.linalg.norm(re.points(o,u,R)[1]-p,axis=1).max()<1e-6
    assert np.max(abs(res['points']-o.transpose(1,0,2)/1e3))<1e-9
    assert np.max(abs((res['end']+.088*(res['orientation']@c.dirs[5]))*1000-p))<1.e-6
    return dict(t=t,s=s,q=q,v=v,a=a,j=j,tau=tau,G=G,p=p,F=F,e=e,power=power,energy=energy,err=err)
def go():
    paths=np.load(ROOT/'curves.npz')
    times=json.loads((ROOT/'times.json').read_text())
    links=bodies();print('masses',np.array([r[0] for r in links]),flush=True)
    write('HY连杆参数.csv','组 质量kg x_m y_m z_m Ixx Ixy Ixz Iyx Iyy Iyz Izx Izy Izz',[[j,m,*x,*I.ravel()] for j,(m,x,I) in enumerate(links,1)])
    m=dyn.validate(AX,links,np.radians(c.zero+Q0*c.sign))
    print('gravity mass',m)
    peak=[];check=[];sens=[];allout=[];variants=[bodies(servo=w) for w in [.7,1.3]]
    for key in paths:
        sp=spline(paths[key]);T,mode,b,w=times[key]
        a=frames(key,sp,times[key],links)
        b2=frames(key,sp,times[key],links,.5)
        diff=abs(abs(a['tau']).max(0)-abs(b2['tau']).max(0)).max()
        print(key,'tau',abs(a['tau']).max(0).round(4),'v',abs(a['v']).max(0).round(2),'check',a['energy'],a['err'],diff,flush=True)
        assert a['energy']<.0005 and a['err']<.002 and diff<.0005
        check.append([key,*m,a['energy'],a['err'],diff])
        t=a['t'];K=h.stats(a['q'])
        for lnk,sv in zip(variants,[.7,1.3]):
            val=solve(lnk,a['q'],a['v'],a['a'])['tau']
            sens.append([key,sv,*abs(val).max(0)])
        for i in range(6):
            u=a['tau'][:,i];g=a['G'][:,i];v=a['v'][:,i];j=np.argmax(abs(u))
            peak.append([key,mode,T,'J'+str(i+1),max(abs(v)),max(abs(a['a'][:,i])),max(abs(a['j'][:,i])),max(abs(u)),np.sqrt(np.trapezoid(u*u,t)/T),max(abs(g)),max(abs(u-g)),t[j],u[j],g[j],max(abs(u*np.radians(v)))])
        cols=['q','v','a','j','tau','G']
        head='t_s 进度 '+' '.join('J'+str(i+1)+'_'+c for c in ['deg','deg_s','deg_s2','deg_s3','Nm','重力Nm'] for i in range(6))+' Xmm Ymm Zmm x轴X x轴Y x轴Z y轴X y轴Y y轴Z σmin κ 总机械功率W'
        write(key+'_1ms.csv',head,np.column_stack([t,a['s'],*[a[k] for k in cols],a['p'],a['F'][:,:,0],a['F'][:,:,1],K[:,0],K[:,2],a['power']]))
        # All three laws with equal path, each at the calculated duration.
        for row in h.data(ROOT/'时间律比较.csv'):
            if row[0]!=key:continue
            T2=float(row[2]);s,q,v,d,j=sample(sp,np.linspace(0,1,round(T2*1000)+1),row[1],float(row[5]),float(row[6]),T2)
            tau=solve(links,q,v,d)['tau']
            allout.append([key,row[1],T2,*abs(tau).max(0),*np.sqrt(np.trapezoid(tau*tau,axis=0)/(len(q)-1))])
    write('轴峰值.csv','路径 时间律 时长s 轴 速度deg_s 加速度deg_s2 加加速度deg_s3 输出峰值Nm 输出RMS_Nm 重力峰值Nm 非重力峰值Nm 峰值时刻s 该刻输出Nm 该刻重力Nm 机械功率峰值W',peak)
    write('动力学核验.csv','路径 重力梯度误差Nm 惯性矩阵最小特征值 能量残差J 功率残差W 减半步长峰值变化Nm',check)
    write('伺服质量敏感性.csv','路径 腕部伺服质量倍数 J1峰值 J2峰值 J3峰值 J4峰值 J5峰值 J6峰值',sens)
    write('时长与力矩.csv','路径 时间律 时长s J1峰值 J2峰值 J3峰值 J4峰值 J5峰值 J6峰值 J1RMS J2RMS J3RMS J4RMS J5RMS J6RMS',allout)
if __name__=='__main__':go()
