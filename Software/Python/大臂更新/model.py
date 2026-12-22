"""Indexed CAD snapshot; SI, Z up. q=0 represents saved pose."""
import csv
from pathlib import Path
import numpy as np
from dynamics import combine,rotation
root=Path(__file__).resolve().parent
def table(name):
    with (root/name).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
index=table('instances.tsv')
names={r['name']:int(r['id']) for r in index}
rekey={r['new_id']:int(r['id']) for r in index}
rows=table('geometry.tsv')
for row in rows:
    assert names[row['name']]==rekey[row['id']]
    row['id']=str(names[row['name']])
g={int(c['id']):c for c in rows}
assert len(g)==422 and '大臂-主动' in g[98]['name'] and '小臂-同步带侧' in g[335]['name']
def arr(x):return np.fromstring(x,sep=' ')
def tr(i):return arr(g[i]['transform'])
Z=np.array([0.,1.,0.])
Y=tr(9)[3:6]
B=np.stack([np.cross(Y,Z),Y,Z])
assert np.allclose(B@B.T,np.eye(3))
def A(i):return B@tr(i)[:9].reshape(3,3).T
def P(i):return B@(tr(i)[9:12]-tr(173)[9:12])
def midpoint(i,j):return (P(i)+P(j))/2
X,Y,Z=np.eye(3)
p2,p3,p4,p5,p6=midpoint(95,97),midpoint(225,226),P(259),midpoint(29,87),P(89)
u4,u5,u6=A(335)[:,0],A(29)[:,2],-A(89)[:,1]
axes=[(np.zeros(3),Z),(p2,Y),(p3,Y),(p4,u4),(p5,u5),(p6,u6)]
def angle(x,y,u):return np.arctan2(np.cross(x,y)@u,x@y)
L2=np.linalg.norm(p3-p2);L3=np.linalg.norm(p5-p3)
def check_axes():
    errors=[]
    for i,j,k,axis in [(95,97,1,Y),(225,226,0,Y),(29,87,2,u5),(259,337,1,u4)]:
        errors.append(np.linalg.norm(np.cross(P(i)-P(j),axis)))
        assert abs(A(i)[:,k]@axis)>0.999999
    for i,r,p,axis in [(98,.035,p2,Y),(99,.035,p3,Y),(335,.0095,p5,u5),(336,.0095,p5,u5),(259,.021,p4,u4),(89,.01575,p6,u6)]:
        holes=[]
        for row in table('axes.tsv'):
            if rekey[row['id']]!=i:continue
            v=arr(row['cylinder'])
            if abs(v[-1]-r)<1e-7 and abs(axis@A(i)@v[3:6])>.999999:
                holes.append(np.linalg.norm(np.cross(P(i)+A(i)@v[:3]-p,axis)))
        errors.append(min(holes))
    errors.extend([np.linalg.norm(np.cross(p5-p4,u4)),np.linalg.norm(np.cross(p6-p5,u6))])
    assert max(errors)<1e-5,errors
    return max(errors)
def extension():
    q2=angle(p3-p2,X,Y)
    q3=angle(p5-p3,X,Y)-q2
    q3=(q3+np.pi)%(2*np.pi)-np.pi
    R=rotation(Y,q2+q3)
    q4=angle(u5,Y,u4)
    R=R@rotation(u4,q4)
    q5=angle(R@u6,X,Y)
    assert np.allclose(R@rotation(u5,q5)@u6,X)
    return np.array([0,q2,q3,q4,q5,0])
flat=extension()
# Joint group = last upstream axis, 0 is fixed.
def group(i):
    if i>404:
        assert g[i]["name"].startswith("大臂组成-")
        return 2
    if 103<=i<=135 or 32<=i<=84 or 228<=i<=254 or 263<=i<=323 or 339<=i<=399 or i==176:return None
    if 154<=i<=184 and i not in (172,179,157,167,169,170,171,183):return 0
    if i in [9,10,149,172,179,157,167,169,170,171,183,209] or 187<=i<=208:return 1
    if i in (8,11,12,13,14,15,151,152,210,211,333,401,402) or 95<=i<=148:return 2
    if 213<=i<=332:return 3
    if i in (1,2,3,4,5,6,7,150,185,335,336,337,338,400,403,404):return 4
    if 17<=i<=93:return 5
    raise ValueError(i)
plates=[98,99,335,336]
def cad(i,row,rho):
    m=arr(row['unit_density_properties'])
    return m[3]*rho,P(i)+A(i)@m[:3],A(i)@np.diag(m[6:9])@A(i).T*rho
def cylinder(m,c,u,D,L):
    axial=m*D**2/8
    side=m*(3*D**2/4+L**2)/12
    return m,c,side*np.eye(3)+(axial-side)*np.outer(u,u)
def build(payload=1.,reach=.100,ecc=0.,servo=1.,belt=.08,rho=1190.,al=2700.,m15=.45,m10=.35,rod_density=2700.):
    data=[]
    def add(j,name,b):data.append((j,name,*b))
    for r in rows:
        i=int(r['id'])
        if not r['unit_density_properties']:continue
        j=group(i)
        if j is None:continue
        steel=('gb' in r['name'] or '螺钉' in r['name'] or '驱动轴' in r['name'] or 'keys' in r['name'])
        density=rho if i in plates else 7800 if steel else al
        if '大臂支撑杆' in r['name']:density=rod_density
        add(j,str(i)+' '+r['name'].split('/')[-1],cad(i,r,density))
    add(0,'GO-M8010-6',cylinder(.53,.034*Z,Z,.096,.0423))
    add(1,'DM-J6248P',cylinder(.660,p2,Y,.076,.0625))
    add(2,'DM-J4340 V1.1',cylinder(.362,p3,Y,.057,.0533))
    for j,u,motor in [(3,u4,291),(4,-u4,367),(5,u6,62)]:
        L=.045 if j==5 else .0555
        # 35-stepper origin is at rear of housing; 42-stepper origin at shaft end.
        plane=P(motor)+u*(.048 if j==5 else -.022)
        add(j,'J%d servo'%(j+1),cylinder(servo*(m10 if j==5 else m15),plane-u*L/2,u,.046,L))
        add(j,'J%d harmonic'%(j+1),cylinder(.085 if j==5 else .177,plane+u*(.022 if j==5 else .024),u,.031 if j==5 else .041,.031 if j==5 else .038))
    add(4,'belt and pulleys (estimate)',cylinder(belt,p5-.060*u4+.035*u5,u4,.025,.12))
    add(6,'payload',cylinder(payload,p5+reach*u6+ecc*np.cross(u5,u6),u6,.090,.130))
    links=[combine([(m,c,I) for j,name,m,c,I in data if j==k]) for k in range(1,7)]
    return links,data
