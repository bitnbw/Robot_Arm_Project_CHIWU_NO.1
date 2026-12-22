from screen import *
# bits: 1 floor, 2 axisymmetric base candidate, 4 non-adjacent arm candidate, 8 tool candidate
L=[8,6,7]
names=['端面','同轴','偏置']
def points(o,a,R):
    return np.array([o[5]+19*a[5],o[5]+88*a[5],o[5]+88*a[5]+50*(R[6]@dirs[4])])
def outputs(q):
    f,z,_,o,a,R,d=analyse(q)
    arm=np.bitwise_or.reduce(f[:,1:6],axis=1)
    zm=np.min(z[:,1:6],axis=1)
    mask=np.array([arm|f[:,j] for j in L])
    floor=np.array([np.minimum(zm,z[:,j]) for j in L])
    mask[floor<=.00005]|=1
    pts=points(o,a,R)
    return np.stack([norm(pts[:,:,:2]),pts[:,:,2],np.arctan2(pts[:,:,1],pts[:,:,0])*180/np.pi,floor,mask],-1),a[5][:,2]
def run(n=20):
 assert len(list(csv.reader(open(out/'相邻组全行程.csv',encoding="utf-8-sig"))))==15
 Q=sample(n)
 M=np.lib.format.open_memmap(out/'data.npy',mode='w+',shape=(3,len(Q),5),dtype='f4')
 az=np.zeros(len(Q),dtype='f4')
 number=0;t=time.time()
 for b in batch(Q,32768):
    m,u=outputs(b);sl=slice(number,number+len(b))
    M[:,sl]=m;az[sl]=u;number+=len(b)
    if number%(131072)==0:print(number,round(time.time()-t,1),flush=True)
 M.flush()
 np.save(out/'az.npy',az)
 for n,s in enumerate(names):
    flag=M[n,:,4].astype('u1')
    print(s,'nominal clear',np.sum(flag==0),'floor',np.sum((flag&1)>0),np.bincount(flag))
if __name__=='__main__':run()
