"""Guyan reduction of the earlier 3D solid components recombined at each equilibrium."""
from upright import *
S=dyn.skew
def test(data,lib,mount,q,kdrive=None):
    # All translations in mm. Spatial support and gravity loads retain each old local basis.
    R0,d0,O0,A0=c.kin(np.zeros(6));R,d,O,U=c.kin(q)
    B=R@R0.transpose(0,2,1)
    def mv(g,p):return B[g]@(p-d0[g])+d[g]
    topo=data['topo']
    portgrp={n:g for i,_,g,*tail in data['plates'] for n in topo[str(i)]}
    center={n:mv(portgrp[n],p) for n,p in data['centers'].items()}
    assert list(center)[:4]==['foot0','foot1','foot2','foot3']
    dof={n:np.arange(6)+i*6 for i,n in enumerate(center)}
    N=6*len(center)
    # Relative free rotation on bearing sides. Apply optional springs only to J2 and J3 drives.
    release={(97,'b2R'):1,(226,'b3R'):2,(27,'b5L'):4}
    if kdrive:release.update({(95,'b2L'):1,(225,'b3L'):2})
    extra={k:N+i for i,k in enumerate(release)};N+=len(extra)
    K=np.zeros((N,N));M=K.copy();F=np.zeros((N,2));net=np.zeros((6,2))
    def point(n,p,m,I,tool=False):
        idx=dof[n];T=np.eye(6);T[:3,3:]=-S(p-center[n])
        force=np.array([0,0,-9.81*m])
        val=np.array([[0.,1.]]) if tool else np.ones((1,2))
        F[idx]+=(T[:3].T@force)[:,None]*val
        net[:]+=np.r_[force,np.cross(p,force)][:,None]*val
        M[np.ix_(idx,idx)]+=m*T[:3].T@T[:3];M[np.ix_(idx[3:],idx[3:])]+=I*1.e6
    for g,n,port,m,p,I in data['other']:
        point(port,mv(g,p),m,B[g]@I@B[g].T)
    ml,x,I=mount.links()[-1];p=R[6]@(x*1000)+d[6]
    point('tip',p,ml,R[6]@I@R[6].T,True)
    for i,k,g,m,p0,o0,v0 in data['plates']:
        names=topo[str(i)];p=mv(g,p0);o=mv(g,o0);v=B[g]@v0
        mat=lib['K'+str(k)];ids=np.concatenate([dof[n] for n in names]+[np.array([extra[i,n]],int) for n in names if (i,n) in extra])
        T=np.zeros((6*len(names),len(ids)))
        for z,n in enumerate(names):
            l=z*6;T[l:l+3,l:l+3]=v.T
            W=np.vstack([-v.T@S(o-center[n]),v.T])
            T[l:l+6,l+3:l+6]=W
            if (i,n) in extra:T[l:l+6,np.where(ids==extra[i,n])[0][0]]=W@U[release[i,n]]
        K[np.ix_(ids,ids)]+=T.T@mat[:,:-3]@T
        M[np.ix_(ids,ids)]+=m*T.T@lib['M'+str(k)]@T
        fg=np.array([0,0,-9.81*m])
        F[ids]-=(T.T@mat[:,-3:]@v.T@fg)[:,None]
        F[dof[names[0]][3:]]+=np.cross(p-o-v@lib['cg'+str(k)],fg)[:,None]
        net+=np.r_[fg,np.cross(p,fg)][:,None]
    if kdrive:
        for key in [(95,'b2L'),(225,'b3L')]:
            j=extra[key];K[j,j]+=1000*kdrive
    K=(K+K.T)/2;M=(M+M.T)/2/1000
    L=np.linalg.cholesky(K[24:,24:])
    u=np.zeros_like(F);u[24:]=np.linalg.solve(L.T,np.linalg.solve(L,F[24:]))
    M1=np.linalg.solve(L,np.linalg.solve(L,M[24:,24:]).T)
    freq=.5/np.pi/np.sqrt(np.linalg.eigvalsh((M1+M1.T)/2)[-3:][::-1])
    res=K@u-F;balance=net.copy()
    for n in list(dof)[:4]:
        v=res[dof[n]];balance+=v;balance[3:]+=S(center[n])@v[:3]
    assert abs(balance[:3]).max()<.003 and abs(balance[3:]).max()<2,(balance,q)
    pose=u[dof['tip']]
    tcp=mount.pos(q)[0][0]
    disp=pose[:3]-S(tcp-center['tip'])@pose[3:]
    return [*disp[:,1],-disp[2,0],-disp[2,1],disp[2,0]-disp[2,1],np.degrees(norm(pose[3:5,1])),*freq,-net[2,1],norm(net[3:5,1])/1000,abs(balance[:3]).max(),abs(balance[3:]).max()/1000]
def go():
    m=Mount();tracks=np.load(input_path('knots.npz'))
    rows=[]
    items=[('准备',tracks['move'][0]),('向左',tracks['pan'][0]),('向右',tracks['pan'][-1]),('移位',tracks['move'][-1]),('抬升',tracks['lift'][-1]),('远伸',h.HOME+[0,0,0,0,0,180])]
    snaps=[]
    for label,q in items:
        P,F=m.pos(q);assert m.check(q).all() and incl(F).max()<1e-6
        snaps.append([label,*q,*P[0],*old.solve(m.links(),q[None,:])['tau'][0]])
    write('静力姿态与力矩.csv','姿态 J1 J2 J3 J4 J5 J6 X Y Z τ1 τ2 τ3 τ4 τ5 τ6',snaps)
    for level in [1,2]:
        data=json.loads((SOURCE/f'components{level}.json').read_text(encoding='utf8'));lib=dict(np.load(SOURCE/f'fe{level}.npz'))
        for desc,q in items:
            for stiff in [None,5000,2000]:
                row=test(data,lib,m,q,stiff)
                rows.append([level,desc,stiff or '锁定',*row])
                if not stiff or (desc=='准备' and level==2):print(level,desc,stiff,np.round(row,5))
    write('整机凝聚静力与模态.csv','网格 位置 肩肘刚度Nm_rad dx_mm dy_mm dz_mm 空载下沉mm 负载总下沉mm 增量下沉mm 工具倾角deg f1_Hz f2_Hz f3_Hz 总支反力N 倾覆Nm 平衡误差N 力矩误差Nm',rows)
if __name__=='__main__':go()
