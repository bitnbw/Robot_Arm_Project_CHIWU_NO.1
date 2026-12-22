from plan import *
def validate(m):
    rand=np.random.default_rng(20261219)
    q=lo+(hi-lo)*rand.random((512,6))
    def independent(u):
        R,d,o,a=re.fk(u)
        F=R[6]@re.F[6]
        return o[5]+(m.L-53)*a[5]-m.h*F[:,:,2],F
    p,f=independent(q);candidates=[];target=[]
    worst=0
    for i,(a,b,seed) in enumerate(zip(p,f,q)):
        k=m.solve(a,b,seed);assert len(k)>0
        worst=max(worst,min(abs(k-seed).max(1)))
        candidates.extend(k);target.extend([i]*len(k))
    pp,ff=independent(np.array(candidates))
    ep=norm(pp-p[target]).max();ea=np.degrees(rxerr(ff,f[target])).max()
    step=1e-6;M=m.J(q);check=M.copy()
    for j,row in enumerate(np.eye(6)):
        u,U=independent(q+row*np.degrees(step));v,V=independent(q-row*np.degrees(step))
        check[:,:3,j]=(u-v)/(2*step*250)
        W=(U-V)@f.transpose(0,2,1)/(2*step);W=(W-W.transpose(0,2,1))/2
        check[:,3:,j]=W[:,[2,0,1],[1,2,0]]
    err=abs(check-M).max()
    det=abs(abs(np.linalg.det(M))-h.yosh(q)).max()
    assert ep<1e-5 and ea<1e-5 and err<1e-7 and det<1e-10 and worst<1e-4
    print('ik',len(candidates),ep,ea,err,det)
    write('独立回代.csv','位形数 候选数 位置误差mm 旋转误差deg 最近解最大误差deg 归一雅可比差 行列式差',[[len(q),len(candidates),ep,ea,worst,err,det]])
def go():
    m=Mount();validate(m)
    tracks=np.load(input_path('motions.npz'))
    knots=np.load(input_path('knots.npz'))
    choice=json.loads(input_path('choice.json').read_text(encoding='utf-8'))
    rows=[];checks=[];mass=[];scenarios=[]
    models=[m.links(.7),m.links(),m.links(1.0,1.3)]
    links=models[1]
    for li in models:
        a,x,I=li[-1];mass.append([a,*((x*1000-m.W)@m.F),*I.ravel()])
    write('末端质量参数.csv','总质量kg x6mm y6mm z6mm Ixx Ixy Ixz Iyx Iyy Iyz Izx Izy Izz',[mass[0],mass[1]])
    for k in tracks:
        u=tracks[k];t=u[:,0];q,v,a,j=np.split(u[:,1:],4,axis=1)
        D=old.solve(links,q,v,a);tau=D['tau'];G=old.solve(links,q)['tau']
        p,F=m.pos(q);K=m.stats(q)
        axis=F[:,:,0];ang=incl(F);az=np.degrees(np.arctan2(axis[:,1],axis[:,0]))
        energy=D['potential']+D['kinetic'];power=(tau*np.radians(v)).sum(1)
        diff=abs(np.trapezoid(power,t)-(energy[-1]-energy[0]))
        dp=max(abs(np.gradient(energy,t,edge_order=2)-power))
        assert ang.max()<1e-4 and diff<1e-4 and dp<.002
        if k!='cycle':
            s=track(spline(knots[k]),choice[k],.5)
            tau2=old.solve(links,s[:,1:7],s[:,7:13],s[:,13:19])['tau']
            delta=max(abs(peak(tau2)-peak(tau)))
            assert delta<.001
        else:delta=''
        checks.append([k,t[-1],K[:,1].max(),ang.max(),margin(q).min(),diff,dp,delta])
        for i in range(6):
            h0=abs(tau[:,i]).argmax()
            rows.append([k,i+1,*[peak(z)[i] for z in (v,a,j,tau,G,tau-G)],t[h0],np.sqrt(np.trapezoid(tau[:,i]**2,t)/t[-1])])
        for i,(li,desc) in enumerate(zip(models,['总量0.7kg','总量1kg','总量1kg伺服增30%'])):
            tau3=old.solve(li,q,v,a)['tau']
            scenarios.append([k,desc,*peak(tau3)])
        head='时间s '+' '.join('J'+str(i+1)+'_'+c for c in ['deg','deg_s','deg_s2','deg_s3','Nm','重力Nm'] for i in range(6))+' 中点X 中点Y 中点Z 收音方位deg 倾角deg σmin κ 总机械功率W'
        write(k+'_1ms.csv',head,np.column_stack([u,tau,G,p,az,ang,K[:,:2],power]))
        print(k,t[-1],peak(tau).round(5),peak(v).round(2),ang.max(),flush=True)
    write('六轴动力学.csv','路径 轴 速度峰值 加速度峰值 加加速度峰值 力矩峰值Nm 重力峰值Nm 运动附加峰值Nm 峰值时刻s RMS力矩Nm',rows)
    write('采样验证.csv','路径 时长s 最大κ 最大倾角deg 最小余量deg 能量残差J 功率误差W 减半步长力矩变化Nm',checks)
    write('质量敏感性.csv','路径 假设 J1 J2 J3 J4 J5 J6',scenarios)
if __name__=='__main__':go()
