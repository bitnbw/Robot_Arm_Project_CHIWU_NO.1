"""Index the new native assembly without substituting older CAD transforms."""
import os,sys,csv,math
from pathlib import Path
root=Path(__file__).resolve().parent
os.chdir(root)
sys.path.insert(0,str(root.parent/'大臂更新'))
import numpy as np
import model as old
from dynamics import rotation
rows=list(csv.DictReader(open('parts.tsv',encoding='utf-8-sig'),delimiter='\t'))
def idx(r):
 if '98_HY-' in r['name']:return 98 if r['name'].endswith('-1') else 99
 return old.names[r['name']]
g={idx(r):r for r in rows}
assert len(g)==len(rows)==422
remap={int(r["id"]):idx(r) for r in rows}
def vals(s):return np.fromstring(s,sep=" ")
def tf(i):return vals(g[i]['xf'])
def U(i):return tf(i)[:9].reshape(3,3).T
Y0=U(9)[:,1];Z0=np.array([0.,1.,0.]);base=np.stack([np.cross(Y0,Z0),Y0,Z0])
p0=tf(173)[9:12]*1e3
X,Y,Z=np.eye(3)
def P(i):return base@(tf(i)[9:12]*1e3-p0)
def A(i):return base@U(i)
coord=np.array([[0.,0.,0.],(P(95)+P(97))/2,(P(225)+P(226))/2,P(259),(P(29)+P(87))/2,P(89)])
dirs=np.stack([Z,Y,Y,A(335)[:,0],A(29)[:,2],-A(89)[:,1]])
def angle(x,y,u):return np.arctan2(np.cross(x,y)@u,x@y)
a0=angle(coord[2]-coord[1],X,Y)
b0=angle(coord[4]-coord[2],X,Y)
q30=(b0-a0+np.pi)%(2*np.pi)-np.pi
R=rotation(Y,a0+q30)
q40=angle(dirs[4],Y,dirs[3]);R=R@rotation(dirs[3],q40)
q50=angle(R@dirs[5],X,Y)
zero=np.degrees([0,a0,q30,q40,q50,0])
# theta=0 is the previous horizontal reference. theta2 is elevation, theta3 is the relative elbow angle.
sign=np.array([1,-1,-1,1,1,1])
def kin(theta):
 q=np.radians(zero+np.array(theta)*sign)
 R=np.eye(3);o=np.zeros(3)
 rots=[R];ds=[o];joints=[];ax=[]
 for p,u,t in zip(coord,dirs,q):
    c=R@p+o;joints.append(c);ax.append(R@u)
    R=R@rotation(u,t);o=c-R@p
    rots.append(R);ds.append(o)
 return np.array(rots),np.array(ds),np.array(joints),np.array(ax)
def grp(i):
 if i==900:return 6
 if g[i]['name'].startswith('J1底座组成-'):return 0
 if 103<=i<=135:return 2
 if 228<=i<=254 or 263<=i<=323:return 3
 if 339<=i<=399:return 4
 if 32<=i<=84:return 5
 if i==176:return 0
 return old.group(i)
def verts(i):
 return np.fromfile(f'tri/{g[i]["id"]}.bin',np.float32).reshape(-1,3).astype(float)*1e3
def mesh(i):return verts(i)@A(i).T+P(i)
ids=sorted(i for i,r in g.items() if float(r['volume'])>0)
def save(fn,head,lines):
 with open(fn,'w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f);w.writerow(head.split())
    for r in lines:w.writerow([f'{x:.9g}' if isinstance(x,(float,np.floating)) else x for x in r])
if __name__=='__main__':
 print('reference',zero,coord,dirs)
 print(kin([0,23,-23,0,0,0])[2:])
 for i in range(417,423):
    p=P(i)+A(i)@[0,46,-5]
    print(i,(rotation(Y,a0)@(p-coord[1])).round(3))
 print('count',len(ids))
 for i in [98,99,95,97,225,226,337,335,336,89,29,87]:
    print(i,P(i).round(2),A(i).round(2).diagonal())
 vec=[]
 for i in ids:
    if Path(f'tri/{g[i]["id"]}.bin').is_file():
        v=verts(i).reshape(-1,3,3)
        vol=abs(np.einsum('ij,ij->',np.cross(v[:,0],v[:,1]),v[:,2])/6)
        vec.append((round(vol/(float(g[i]['volume'])*1e9),3),i))
 print('vols',len(vec),sorted(vec)[:7],sorted(vec)[-7:])
 print('missing',[(i,g[i]['name']) for i in ids if not Path(f'tri/{g[i]["id"]}.bin').exists()][:3])
