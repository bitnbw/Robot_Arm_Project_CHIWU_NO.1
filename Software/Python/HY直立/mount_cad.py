"""Unbored fit-check envelopes in mm. Origin is outer plane of the J6 reference disk."""
from upright import *
import gmsh
import os
def make():
    os.chdir(DIR);gmsh.initialize();gmsh.option.setNumber('General.Terminal',0)
    occ=gmsh.model.occ
    def init(name):
        gmsh.clear();gmsh.model.add(name)
    def box(a,b,c,l,w,d):return (3,occ.addBox(a,b,c,l,w,d))
    def cy(x,y,z,r,l):return (3,occ.addCylinder(x,y,z,0,0,l,r))
    def tube(z,r,l,k):
        return occ.cut([cy(86,0,z,r,l)],[cy(86,0,z-1,k,l+2)])[0][0]
    def union(shapes):
        a=occ.fuse(shapes[:1],shapes[1:])[0]
        assert len(a)==1
        return a[0]
    def blank():
        return union([box(0,-14,-14,6,28,28),box(6,-14,-10,7,28,20),box(13,-14,-10,13,7,20),box(13,7,-10,13,7,20),box(6,-14,10,20,28,4)])
    def save(name,n):
        occ.synchronize();v=gmsh.model.getEntities(3)
        assert len(v)==n
        gmsh.write(name+'.step')
        init('readback');a=occ.importShapes(name+'.step');occ.synchronize()
        assert len(gmsh.model.getEntities(3))==n
        print(name,n,gmsh.model.getBoundingBox(-1,-1),flush=True)
    try:
        init('clamp');blank();save('HY_Fork_blank',1)
        init('upright');blank()
        union([tube(-6,60,12,54),box(13,-6,-10,21,12,20)])
        cy(86,0,-40,26,162);cy(86,0,-115,16,75)
        save('HY_Upright_layout',4)
        init('pairs')
        fork=blank();outer=union([tube(-6,60,12,54),box(13,-6,-10,21,12,20)])
        inter=occ.intersect([fork],[outer])[0]
        assert not any(occ.getMass(*k)>1.e-6 for k in inter if k[0]==3)
        init('disk')
        occ.addCylinder(-4,0,0,4,0,0,12)
        save('HY_Disk_reference',1)
    finally:gmsh.finalize()
if __name__=='__main__':make()
