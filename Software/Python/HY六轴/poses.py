from cad import *
major=[153,186,94,212,334,16,900]
def top(i):return i==900 or '/' not in g[i]['name']
def orient(i):
 if i==900:return np.stack([dirs[4],np.cross(dirs[5],dirs[4]),dirs[5]],1),coord[5]+dirs[5]*19
 return A(i),P(i)
def transforms(q):
 R,d,j,a=kin(q)
 out={}
 for i in [k for k in g if top(k)]+[36,98,99,900]:
    h=major.index(i) if i in major else grp(i)
    V,p=orient(i)
    U=base.T@R[h]@V;v=base.T@(R[h]@p+d[h])+p0
    out[i]=np.r_[U.T.ravel(),v*.001,1.,0.,0.,0.]
 return out
def makepose(label,q):
 orig=transforms(-zero*sign);tar=transforms(q)
 with open('pose_'+label+'.tsv','w',encoding='utf-8-sig') as f:
    for i,T in tar.items():
        name=g[i]['name'] if i!=900 else 'J6_REF'
        ref=0 if i in major or not top(i) else major[grp(i)]
        print(i,name,ref,*[' '.join('%.16g'%s for s in v) for v in (orig[i],T)],sep='\t',file=f)
if __name__=='__main__':
 makepose('home',[0,23,-23,0,0,0])
 for j in range(6):
    q=np.array([0.,23,-23,0,0,0]);q[j]+=3
    makepose('j%d'%(j+1),q)
 save('实例索引.csv','编号 新版ID 刚体组 名称 源配置 实体体积mm3 面片数',[[i,g[i]['id'],grp(i),g[i]['name'],g[i]['cfg'],float(g[i]['volume'])*1e9,len(verts(i))//3] for i in ids])
