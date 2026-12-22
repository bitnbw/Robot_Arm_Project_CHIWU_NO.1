from plan import *
import base64
def mic_mesh():
    # W in axial coordinates, +X toward ring, local +Z up. Attachment and mic move only through the CAD rotation.
    blocks={}
    def add(i,tri):blocks.setdefault(i,[]).extend(tri)
    def quad(i,a,b,c,d):add(i,[[a,b,c],[c,d,a]])
    def cyl(i,a,b,r,n=40):
        a=np.array(a);b=np.array(b);u=b-a;u=u/norm(u)
        v=np.cross(u,[0,0,1] if abs(u[-1])<.9 else [1,0,0]);v/=norm(v)
        th=np.arange(n+1)*np.pi*2/n
        h=r*(np.outer(np.cos(th),v)+np.outer(np.sin(th),np.cross(u,v)))
        for p,q in zip(h,h[1:]):
            quad(i,a+p,a+q,b+q,b+p);add(i,[[a,a+q,a+p],[b,b+p,b+q]])
    def ring(i,z,r,inner,w):
        th=np.linspace(0,2*np.pi,81)
        a=np.array([162.,0,z]);g=np.array([0,0,w])
        for p,q in zip(th,th[1:]):
            u=np.array([math.cos(p),math.sin(p),0]);v=np.array([math.cos(q),math.sin(q),0])
            b,t=a+r*u,a+r*v;e,f=a+inner*u,a+inner*v
            quad(i,b,t,t+g,b+g);quad(i,e,e+g,f+g,f);quad(i,b+g,t+g,f+g,e+g);quad(i,b,e,f,t)
    def box(i,x,y,z,l,w,t):
        v=np.array(list(itertools.product([x,x+l],[y,y+w],[z,z+t])))
        for indices in [[0,1,3,2],[4,6,7,5],[0,4,5,1],[2,3,7,6],[0,2,6,4],[1,5,7,3]]:
            quad(i,*v[indices])
    box(910,76,-14,-14,6,28,28);box(910,82,-14,-10,7,28,20)
    for y in [-14,7]:box(910,89,y,-10,13,7,20)
    box(910,82,-14,10,20,28,4);box(912,89,-6,-10,21,12,20)
    ring(912,-6,60,54,12);ring(913,-3,60,59,2)
    cyl(911,[162,0,-40],[162,0,48],26)
    cyl(914,[162,0,48],[162,0,119],24.7,64)
    for z in np.arange(50,119,4):ring(911,z,25,24.5,.95)
    for z in [-40,46,119]:ring(915,z,26,24,3)
    cyl(911,[162,0,119],[162,0,122],24)
    # Front gold mark on the side wall
    cyl(913,[186,0,37],[188,0,37],5)
    ring(912,-30,31,26,57)
    for k in range(8):
        v=k*np.pi/4
        for sg in (-1,1):
            def pt(a,r,z):return [162+r*np.cos(a),r*np.sin(a),z]
            cyl(916,pt(v+.2*sg,30,25*sg),pt(v,55,0),1.6,10)
    cyl(915,[162,0,-54],[162,0,-40],15)
    cyl(911,[162,0,-90],[162,0,-54],13)
    cyl(911,[162,0,-115],[162,0,-90],5)
    cyl(915,[162,0,-89],[162,0,-79],14)
    mesh,b=json.loads((h.CAD/'display.json').read_text(encoding='utf-8'))
    oldbuf=base64.b64decode(b);end=max(a+n for i,g,a,n in mesh if i!=901)
    mesh=[a for a in mesh if a[0]!=901];out=[oldbuf[:end*12]];m=Mount()
    for i,v in blocks.items():
        t=np.array(v,float)
        # Mirror local Y and Z into the HY tool basis, a proper rotation.
        t=m.W+(t*[1,-1,-1])@m.F.T
        normal=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0])
        normal/=np.maximum(norm(normal)[:,None],1e-10)
        p=t.reshape(-1,3)
        mesh.append([i,6,end,len(p)]);end+=len(p)
        out.append(np.c_[np.round(p*32),np.repeat(normal*32000,3,axis=0)].astype('<i2').tobytes())
    return mesh,base64.b64encode(b''.join(out)).decode()
def prep():
    m=Mount();mesh,b=mic_mesh()
    tracks={};base=np.load(input_path('motions.npz'));paths=np.load(input_path('knots.npz'))
    opts=json.loads(input_path('choice.json').read_text(encoding='utf-8'))
    for key in ['cycle','pan','move','lift','original','joint_pan']:
        if key=='joint_pan':
            sp=spline(paths['pan'][[0,-1]]);args=min(laws(sp));d=track(sp,args)
        else:d=base[key]
        take=np.unique(np.r_[np.arange(0,len(d),20),len(d)-1])
        t=d[take,0];q,v,a,j=np.split(d[take,1:],4,axis=1)
        tau=old.solve(m.links(),q,v,a)['tau']
        P,F=m.pos(q);K=m.stats(q)
        R,ds,o,ax=re.fk(q)
        V=np.tile(np.eye(4),(len(t),7,1,1));V[:,:,:3,:3]=R.transpose(1,0,2,3);V[:,:,:3,3]=ds.transpose(1,0,2)
        az=np.degrees(np.arctan2(F[:,1,0],F[:,0,0]))
        vals=np.column_stack([t,t/t[-1],q,v,a,j,tau,P,az,incl(F),K[:,0],K[:,1],margin(q),o.transpose(1,0,2).reshape(len(t),-1),V.transpose(0,1,3,2).reshape(len(t),-1)]).astype('<f4')
        assert vals.shape[1]==170
        tracks[key]=dict(T=round(float(t[-1]),3),n=len(t),at=-1,data=base64.b64encode(vals.tobytes()).decode())
    template=(SOURCE/'viewer.in').read_text(encoding='utf8')
    for key,val in [('DATA',tracks),('INDEX',mesh),('DEFAULTS',{}),('LIMITS',CAP.tolist()),('BODY',b)]:
        template=template.replace('__'+key+'__',json.dumps(val,ensure_ascii=False,separators=(',',':')))
    (DIR/'直立麦克风回放.html').write_text(template,encoding='utf8')
if __name__=='__main__':prep()
