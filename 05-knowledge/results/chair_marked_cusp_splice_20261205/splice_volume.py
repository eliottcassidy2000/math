"""Extend the marked cusp overlay into both 3D pieces and glue.
Output generalized tetrahedron face pairings; these are not 4D sphere facets.
"""
from fractions import Fraction as R
from collections import defaultdict
import itertools as I
import json,pathlib,sys
import regina
from cusp_chart import CORNERS

def avg(V):
    return tuple(sum(s,R(0))/len(V) for s in zip(*V))
def cv(i,wts):
    u=[R(0)]*4;u[i]=R(2,3)
    for k,b in zip(CORNERS[i],wts):u[k]=b/3
    return tuple(u)
def cvertex(i,j):return cv(i,[R(k==j) for k in CORNERS[i]])
def perm(v,p):
    q=[0]*4
    for i in range(4):q[p[i]]=v[i]
    return tuple(q)
class Pieces:
    def __init__(self,L,Ri,D):
        self.docs=[L,Ri];self.D=D;self.F=[];self.owners=[]
        self.border={};self.tri_abs={};self.cover={};self.outer=[]
    def make(self,side):
        D=self.D; doc=self.docs[side];name=('source','target')[side]
        marks=doc['tetrahedron_peripheral_curves'][0];cusp=D[name+'_cusp']
        override=defaultdict(list)
        for n,T in enumerate(D['triangles']):
            k,i=T[name+'_ideal_corner']
            override[k,i].append((n,tuple(cv(i,[R(z) for z in x]) for x in T[name+'_barycentric'])))
        for k,g in enumerate(doc['tetrahedron_face_pairings']):
            F=[];pool={}
            for i,colour in enumerate(marks[k]):
                if colour==cusp:
                    assert override[k,i]
                    cuspfaces=override[k,i]
                else:
                    cuspfaces=[(None,tuple(cvertex(i,j) for j in CORNERS[i]))]
                for idx,t in cuspfaces:
                    key=tuple(sorted(t));assert key not in pool
                    pool[key]=('cusp',i,idx,t)
                    F.append(t)
            verts={x for face in F for x in face}
            for j in range(4):
                # Within this hexagon, the long edges join paired truncation vertices.
                a,b,c=[r for r in range(4) if r!=j]
                ring=[cvertex(i,z) for i,z in ((a,b),(b,a),(b,c),(c,b),(c,a),(a,c))]
                rim=[]
                for i,(u,v) in enumerate(zip(ring,ring[1:]+ring[:1])):
                    h=next(k for k in range(4) if u[k]!=v[k])
                    pts=set()
                    for w in verts:
                        t=(w[h]-u[h])/(v[h]-u[h])
                        if 0<=t<1 and tuple(a+(b-a)*t for a,b in zip(u,v))==w:pts.add((t,w))
                    assert (R(0),u) in pts
                    rim.extend(w for t,w in sorted(pts))
                center=avg(ring)
                for u,v in zip(rim,rim[1:]+rim[:1]):
                    t=(center,u,v);key=tuple(sorted(t));assert key not in pool
                    pool[key]=('hex',j,None,t);F.append(t)
            cell=(R(1,4),)*4;inside=defaultdict(list)
            for t in F:
                a=len(self.F);v=(cell,*t);self.F.append(v);self.owners.append((side,k));self.cover[a]=[None]*4
                for j in range(4):
                    face=tuple(sorted(v[:j]+v[j+1:]))
                    if j==0:
                        kind,q,idx,orientation=pool[face]
                        if kind=='hex':self.border[side,k,q,face]=(a,j)
                        elif idx is not None:self.tri_abs[side,idx]=(a,j,orientation)
                        else:self.outer.append({'tet':a,'face':j,'original_tet':k,'original_cusp_corner':q,'side':side,'local_positions':[t.index(cvertex(q,z))+1 for z in CORNERS[q]]})
                    else:inside[face].append((a,j))
            for arr in inside.values():
                assert len(arr)==2,(side,k,arr)
                a,j=arr[0];b,i=arr[1];self.glue(a,j,b,i,lambda z:z)
    def glue(self,a,j,b,i,m):
        assert self.cover[a][j] is None and self.cover[b][i] is None
        A,B=self.F[a],self.F[b]
        p=[i if v==j else B.index(m(A[v])) for v in range(4)]
        assert len(set(p))==4
        q=[p.index(v) for v in range(4)]
        self.cover[a][j]=(b,p);self.cover[b][i]=(a,q)
    def assemble(self):
        for side in range(2):self.make(side)
        for (side,k,q,face),u in self.border.items():
            a,j=u
            if self.cover[a][j] is not None:continue
            ns,ps=self.docs[side]['tetrahedron_face_pairings'][k];p=ps[q]
            v=tuple(sorted(perm(z,p) for z in face));b,i=self.border[side,ns[q],p[q],v]
            self.glue(a,j,b,i,lambda z:perm(z,p))
        for n in range(len(self.D['triangles'])):
            (a,j,u),(b,i,v)=[self.tri_abs[side,n] for side in range(2)]
            d=dict(zip(u,v));self.glue(a,j,b,i,lambda z:d[z])
        assert len(self.tri_abs)==2*len(self.D['triangles'])
        return [self.cover[i] for i in range(len(self.F))]
def audit(G):
    T=regina.Triangulation3()
    T.newTetrahedra(len(G))
    for a,row in enumerate(G):
        for j,rec in enumerate(row):
            if rec is None or T.tetrahedron(a).adjacentSimplex(j) is not None:continue
            b,p=rec;T.tetrahedron(a).join(j,T.tetrahedron(b),regina.Perm4(*p))
    assert T.isValid() and T.isOrientable() and T.isConnected() and not T.isIdeal()
    assert T.countBoundaryComponents()==1 and T.boundaryComponent(0).eulerChar()==0
    return {"tetrahedra":T.size(),"homology_Mayer_Vietoris":"Z (linking zero; splice kills mu_J and mu_T)","boundary_components":T.countBoundaryComponents(),"chi":T.eulerCharTri()}
def p(f):return json.loads(pathlib.Path(f).read_text())
if __name__=='__main__':
    L,Ri,D=map(p,sys.argv[1:4]);A=Pieces(L,Ri,D)
    G=A.assemble();print("assembled",len(G),file=sys.stderr,flush=True);summary=audit(G);print(summary,file=sys.stderr)
    print(json.dumps({"scope":"Closed up the Figure-4 companion cusp only; not the 4-dimensional knot bar or exotic sphere",
        "summary":summary,"pairings":G,"source_tet_attribution":A.owners,
        "remaining_cusp_face_attribution":A.outer,"splice_faces":[[list(A.tri_abs[s,n][:2]) for s in range(2)] for n in range(len(D["triangles"]))]},separators=(',',':')))
