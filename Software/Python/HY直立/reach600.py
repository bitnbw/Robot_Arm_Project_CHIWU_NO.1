from upright import *
def run():
    rows=[]
    for L in [152,162,172,182]:
        m=Mount(L);links=m.links()
        for z in range(200,451,10):
            q=m.solve(seq(600,z,-60),rot(-60))
            if len(q):
                q=q[m.check(q)]
            if len(q):
                med=margin(q);kap=m.stats(q)[:,1];j=np.lexsort((kap,-med))[0]
                tau=old.solve(links,q[j:j+1])['tau'][0]
                rows.append([L,L-136,z,len(q),int(np.any((med>=5)&(kap<=30))),med[j],kap[j],*q[j],*tau])
            else:rows.append([L,L-136,z,0,0]+['']*14)
        good=[r[2] for r in rows if r[0]==L and r[4]]
        print(L,good,flush=True)
    write('600mm侧接长度比较.csv','Lmm 净跨mm Zmm 终点通过数 有余量5度且κ不超30 最大余量deg 对应κ J1 J2 J3 J4 J5 J6 τ1 τ2 τ3 τ4 τ5 τ6',rows)
if __name__=='__main__':run()
