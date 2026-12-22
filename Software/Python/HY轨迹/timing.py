from planner import *
# Trial limits at JOINT outputs, not motor ratings. Units deg/s, deg/s², deg/s³.
CAP=np.array([[45,30,45,75,60,90],[90,60,90,150,120,180],[360,240,360,600,480,720]],float)
def base(t,mode):
    t=np.asarray(t)
    if mode=='Q':
        return (t**3*(10+t*(-15+6*t)),30*t**2*(1-t)**2,60*t*(1-t)*(1-2*t),60-360*t+360*t*t)
    # Seven segments: jerk up, constant acceleration, jerk down, cruise, mirrored deceleration.
    s=np.zeros_like(t);v=s.copy();a=s.copy();j=s.copy()
    for z,k in [(0,1),(1,-1),(2,-1),(3,1),(5,-1),(6,1),(7,1)]:
        u=np.maximum(0.,t-z/8);b=k*512/10
        s+=b*u**3/6;v+=b*u*u/2;a+=b*u;j+=b*(t>=z/8)
    return s,v,a,j
def warp(x,b,w):
    if w==0:return x,x*0+1,x*0,x*0
    H=((1-b)**3+b**3)/3+w
    return (((x-b)**3+b**3)/3+w*x)/H,((x-b)**2+w)/H,2*(x-b)/H,x*0+2/H
def compose(t,mode,b,w):
    x,v,a,j=base(t,mode);s,l,m,n=warp(x,b,w)
    return s,l*v,m*v*v+l*a,n*v**3+3*m*v*a+l*j
def sample(sp,t,mode,b,w,T):
    s,v,a,j=compose(t,mode,b,w);s=np.clip(s,0.,1.)
    v=v[:,None]/T;a=a[:,None]/T**2;j=j[:,None]/T**3
    q=sp(s);q1=sp(s,1);q2=sp(s,2)
    return s,q,q1*v,q2*v*v+q1*a,sp(s,3)*v**3+3*q2*v*a+q1*j
def cap(sp,mode,b,w,n=4096):
    # Split at all mapped spline knots, jerk switches, and scalar extrema.
    k=sp.x[1:-1]
    l=np.zeros_like(k);r=np.ones_like(k)
    for _ in range(46):
        m=(l+r)/2;idx=compose(m,mode,b,w)[0]<k
        l[idx]=m[idx];r[~idx]=m[~idx]
    t=np.unique(np.r_[np.linspace(0,1,n+1),np.arange(9)/8,.5-np.sqrt(3)/6,.5+np.sqrt(3)/6,(l+r)/2])
    x,v,a,j=base(t,mode)
    def both(y):return np.maximum(abs(y[1:]),abs(y[:-1]))
    u0,u1,u2=both(v),both(a),both(j)
    s,L,M,N=warp(x,b,w);L=both(L);M=both(M);N=both(N)
    # Cubic warp. Use absolute upper factors and the triangle inequality.
    speed=L*u0
    acc=M*u0**2+L*u1;jerk=N*u0**3+3*M*u0*u1+L*u2
    vl=sp(s,1);ac=sp(s,2)
    vtop=np.maximum(both(vl),abs(vl[:-1]+.5*np.diff(s)[:,None]*ac[:-1]))
    atop=both(ac);jtop=abs(sp((s[1:]+s[:-1])/2,3))
    v=speed[:,None];a=acc[:,None];j=jerk[:,None]
    bounds=np.stack([np.max(mat,0) for mat in (vtop*v,atop*v**2+vtop*a,jtop*v**3+3*atop*v*a+vtop*j)])
    return bounds
def duration(bounds):
    c=(bounds/CAP)**(1./np.arange(1,4)[:,None])
    return math.ceil(c.max()*1.005*100)/100,['速度','加速度','加加速度'][c.argmax()//6],c.argmax()%6+1
def go():
    paths=np.load(ROOT/'curves.npz');rows=[];trials=[];winners={}
    for key in paths:
        sp=spline(paths[key])
        for mode in ['Q','S','W']:
            b=w=0.
            if mode=='W':
                # Tune a monotone speed warp in front of the path, retaining common progress on all axes.
                opt=[]
                for b0 in [.36,.40,.44,.48,.52,.56,.60,.64]:
                    for w0 in [.02,.04,.06,.08,.12,.18,.24,.36]:
                        _,_,v,a,j=sample(sp,np.linspace(0,1,2049),'S',b0,w0,1.)
                        est=duration(np.stack([abs(m).max(0) for m in [v,a,j]]))[0]
                        opt.append((est,b0,w0))
                candidates=[]
                for _,b0,w0 in sorted(opt)[:6]:
                    B=cap(sp,'S',b0,w0)
                    d=duration(B)[0]
                    trials.append([key,b0,w0,d]);candidates.append((d,b0,w0))
                _,b,w=min(candidates)
            bounds=cap(sp,mode,b,w)
            T,bind,idx=duration(bounds)
            qbound=bounds/T**np.arange(1,4)[:,None]
            t=np.linspace(0,1,20001);s,q,v,a,j=sample(sp,t,mode,b,w,T)
            top=np.stack([abs(m).max(0) for m in [v,a,j]])
            assert np.all(top<=qbound+1.e-6) and np.max(qbound/CAP)<=1
            assert abs(q[[0,-1]]-paths[key][[0,-1]]).max()<1e-8 and abs(v[[0,-1]]).max()<1e-7 and abs(a[[0,-1]]).max()<1e-6 and np.diff(s).min()>-1.e-11
            rows.append([key,mode,T,bind,'J'+str(idx),b,w,*np.max(top/CAP,1),*np.max(qbound/CAP,1),*qbound.ravel()])
            if key not in winners or T<winners[key][0]:winners[key]=[T,mode,b,w]
        print(key,[(r[1],r[2],r[3],r[4]) for r in rows[-3:]],winners[key],flush=True)
    write('时间律比较.csv','路径 时间律 时长s 主约束 关节 b w 速度采样比 加速度采样比 加加速度采样比 速度上界比 加速度上界比 加加速度上界比 '+' '.join(f'J{i}{k}上界' for k in ['速度','加速度','加加速度'] for i in range(1,7)),rows)
    write('进度调节候选.csv','路径 b w 保守时长s',trials)
    write('仿真限值.csv','量 J1 J2 J3 J4 J5 J6',[[n,*c] for n,c in zip(['速度deg_s','加速度deg_s2','加加速度deg_s3'],CAP)])
    (ROOT/'times.json').write_text(json.dumps(winners,indent=2),encoding='utf8')
if __name__=='__main__':go()
