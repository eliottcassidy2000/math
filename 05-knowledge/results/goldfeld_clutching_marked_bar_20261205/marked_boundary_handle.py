"""Attach §2.4 P×I on a meridional annulus to the compact satellite exterior.
The output also retains a/b cuffs and the longitude-based arc specifying d.
"""
import itertools as it
from fractions import Fraction as F
from collections import defaultdict,Counter
from math import floor,ceil
import json,sys,pathlib
import regina
from torus_overlay import add,sub,times,clip,edges,turn,area2,cross,mod
from cusp_chart import CORNERS
from splice_volume import avg

def poly(p):
    return p if area2(p)>0 else p[::-1]
def bary(p,a):
    x,y,z=p
    D=cross(sub(y,x),sub(z,x))
    j=cross(sub(a,x),sub(z,x))/D;k=cross(sub(y,x),sub(a,x))/D
    b=(1-j-k,j,k)
    assert min(b)>=0
    return b
def mix(t,B):return tuple(sum(x*y for x,y in zip(t,v)) for v in zip(*B))
def key(s):return tuple(sorted(s))
def incident(a,b,P):
    j=next(j for j,(x,y) in enumerate(zip(a,b)) if x!=y)
    V=[]
    for x in P:
        t=(x[j]-a[j])/(b[j]-a[j])
        if 0<=t<1 and tuple(u+(v-u)*t for u,v in zip(a,b))==x:V.append((t,x))
    assert (F(0),a) in V
    return [x for t,x in sorted(set(V))]

def grid_tri(i,j):
    x,y,z,w=[(F(a,16),F(b,2)) for a,b in ((i,j),(i+1,j),(i+1,j+1),(i,j+1))]
    return [(x,y,z),(x,z,w)]

def refinement(cusp):
    fine=defaultdict(list); patch=[]
    for u in cusp['lifted_triangles']:
        P=[tuple(F(s) for s in g) for g in u['lift']]
        assert u['barycentric']==[['1','0','0'],['0','1','0'],['0','0','1']]
        a,b=(range(floor(n*min(z)),ceil(n*max(z))) for n,z in zip((16,2),zip(*P)))
        local=0
        for i,j in it.product(a,b):
            for Q in grid_tri(i,j):
                R=poly(P)
                for q,w in edges(Q):
                    if not R:break
                    R=clip(R,q,w)
                if len(R)<3 or area2(R)==0:continue
                ctr=avg(R)
                for v,w in edges(R):
                    f=(ctr,v,w);local+=area2(f)
                    H=[bary(P,g) for g in f]
                    tag=len(patch);patch.append((i%16,j%2,f))
                    fine[u['tet'],u['ideal_vertex']].append((tag,f,H,(i,j)))
        assert local==abs(area2(P))
    E=defaultdict(list)
    for i,j,f in patch:
        for u,v in edges(f):E[key((mod(u),mod(v)))].append((mod(u),mod(v)))
    assert all(len(s)==2 and s[0]==s[1][::-1] for s in E.values())
    return fine,patch

class Mesh:
    def __init__(self,G):
        self.G=[list(x) for x in G];self.tet={};self.bound={}
    def add(self,V):
        n=len(self.G);self.G.append([None]*4);self.tet[n]=V;return n
    def link(self,a,j,b,k,p):
        assert self.G[a][j] is None and self.G[b][k] is None
        assert key(p)==(0,1,2,3) and p[j]==k
        self.G[a][j]=[b,p];self.G[b][k]=[a,[p.index(z) for z in range(4)]]
    def glue(self,a,b,f):
        i,j=a;k,l=b
        V,W=self.tet[i],self.tet[k]
        return self.link(i,j,k,l,[l if h==j else W.index(f(x)) for h,x in enumerate(V)])
    def polyhedron(self,F,center):
        inner=defaultdict(list);R=[]
        for face in F:
            v=(center,*face);i=self.add(v);R.append((i,0))
            for j in range(1,4):inner[key(v[:j]+v[j+1:])].append((i,j))
        for U in inner.values():
            assert len(U)==2
            self.glue(*U,lambda x:x)
        return R

def cusp_collar(M,old_doc,original,ref):
    sid={};up={};old={tuple([f["original_tet"],f["original_cusp_corner"]]):f for f in old_doc["remaining_cusp_face_attribution"]}
    g=original["tetrahedron_face_pairings"]
    F0=[tuple(F(i==j) for i in range(3)) for j in range(3)]
    for (t,v),pieces in ref.items():
        A=old[t,v]
        lower=tuple((*a,F(0)) for a in F0)
        upper=[tuple((*a,F(1)) for a in h) for _,_,h,_ in pieces]
        pts=set(it.chain.from_iterable(upper));R=[lower]+upper
        side=[]
        for i in range(3):
            j=(i+1)%3;k=(i+2)%3
            a,b=lower[i],lower[j]
            c,d=(*F0[j],F(1)),(*F0[i],F(1))
            trace=incident(c,d,pts)
            rim=[a,b]+trace+[d];cen=avg(rim)
            for z,w in edges(rim):side.append((k,(cen,z,w)))
        R += [x for _,x in side]
        cells=M.polyhedron(R,(F(1,3),F(1,3),F(1,3),F(1,2)))
        bot,_=cells[0];i,j=A['tet'],A['face']
        o=A['local_positions'];p=[0 if a==j else 1+o.index(a) for a in range(4)]
        M.link(i,j,bot,0,p)
        for (tag,f,_,cell),rec in zip(pieces,cells[1:1+len(upper)]):up[tag]=(rec,f,cell)
        for (k,f),rec in zip(side,cells[1+len(upper):]):
            sid[t,v,k,key(f)]=rec
    for (t,v,k,f),u in sid.items():
        if M.G[u[0]][0] is not None:continue
        z=CORNERS[v][k];other,ps=g[t]
        t1=other[z];v1=ps[z][v];perm=[CORNERS[v1].index(ps[z][w]) for w in CORNERS[v]]
        def xt(x):
            y=list(x)
            for a,b in enumerate(perm):y[b]=x[a]
            return tuple(y)
        w=sid[t1,v1,perm[k],key(map(xt,f))];M.glue(u,w,xt)
    return up

def pants():
    tri=[];hole={(1,1),(3,1)}
    for x,y in it.product(range(5),range(3)):
        if (x,y) in hole:continue
        a,b,c,d=(x,y),(x+1,y),(x+1,y+1),(x,y+1)
        tri.extend([(a,b,c),(a,c,d)])
    rim=[(x,0) for x in range(5)]+[(5,y) for y in range(3)]+[(x,3) for x in range(5,0,-1)]+[(0,y) for y in range(3,0,-1)]
    assert len(rim)==16
    return tri,rim

def handle(M,up):
    P,rim=pants(); rimedge={key((u,v)):(x,u,v) for x,(u,v) in enumerate(edges(rim))}
    sidefill=defaultdict(list);boundary_paths=defaultdict(list)
    for tag,(dest,ring,(i,j)) in up.items():
        if j%2:continue
        u,v=rim[i%16],rim[(i+1)%16]
        def coord(x,y):
            s=x*16-i
            q=tuple(F(a)+(b-a)*s for a,b in zip(u,v))
            return (*q,y*2-j)
        T=tuple(coord(*a) for a in ring)
        sidefill[key((u,v))].append((T,dest))
    Z={x for v in sidefill.values() for T,_ in v for x in T}
    cmap={}
    ports=Counter(key((u,v)) for f in P for u,v in edges(f))
    outside=[]
    for f in P:
        bot=tuple((*p,F(0)) for p in f);top=tuple((*p,F(1)) for p in f)
        R=[];tags=[]
        def side(rim,meta,H):
            mid=avg(rim)
            for i,(a,b) in enumerate(edges(rim)):
                r=incident(a,b,H|set(rim))
                for u,v in edges(r+[b]):
                    if v!=r[0] or len(r)==1: # take consecutive segments, not the final loop-back
                        if u==b:continue
                        R.append((mid,u,v));tags.append((meta,None))
        side(list(bot),('level',0),Z);side(list(top),('level',1),Z)
        for i in range(3):
            j=(i+1)%3;w=key((f[i],f[j]))
            if w in sidefill:
                for t,d in sidefill[w]:R.append(t);tags.append((('annulus',w),d))
            else:
                rim2=[bot[i],bot[j],top[j],top[i]]
                side(rim2,('side',w),Z)
        C=M.polyhedron(R,avg(bot+top))
        for (meta,dest),t,q in zip(tags,R,C):
            if dest:
                j,k=dest
                # order on each target and on each overlay record is preserved
                M.link(j,k,q[0],0,[0,1,2,3])
            elif meta[0]=='side' and ports[meta[1]]==2:
                k=key(t)
                if k in cmap:M.glue(cmap.pop(k),q,lambda x:x)
                else:cmap[k]=q
            else:outside.append((q,t))
    assert not cmap
    return outside

def marked_ports(outside,up):
    def segments(A,B,faces):
        k=next(i for i,(a,b) in enumerate(zip(A,B)) if a!=b)
        chosen=[]
        for (tet,face),tri in faces:
            for i,j in ((0,1),(1,2),(2,0)):
                x,y=tri[i],tri[j]
                def locate(p):
                    t=(p[k]-A[k])/(B[k]-A[k])
                    return t if 0<=t<=1 and tuple(a+(b-a)*t for a,b in zip(A,B))==p else None
                u,v=locate(x),locate(y)
                if u is None or v is None or u==v:continue
                if v<u:u,v,i,j=v,u,j,i
                chosen.append((u,v,tet,face,i+1,j+1))
        unique={}
        for row in chosen:unique.setdefault(row[:2],row[2:])
        cover=sorted(unique)
        assert cover and cover[0][0]==0 and cover[-1][1]==1 and all(b==c for (a,b),(c,d) in zip(cover,cover[1:]))
        return [unique[x] for x in cover]
    def walk(loop,faces):return [p for u,v in zip(loop,loop[1:]) for p in segments(u,v,faces)]
    top=lambda vs,h:[tuple(map(F,(*v,h))) for v in vs]
    a=[(1,1),(2,1),(2,2),(1,2),(1,1)];b=[(3,1),(4,1),(4,2),(3,2),(3,1)]
    inner=[(0,0),(1,1)]
    outer=[]
    for (tet,face),tri,(i,j) in up.values():
        if j%2==0:continue
        # Shift to the marked complementary annulus [1/2,1] and x=0.
        w=[(p[0]-((i+1)//16 if i%16==15 else i//16),p[1]-j//2) for p in tri]
        outer.append(((tet,face),w))
    strip=segments((F(0),F(1,2)),(F(0),F(1)),outer)
    return {"a_start":walk(top(a,0),outside),"a_end":walk(top(a,1),outside),"b_start":walk(top(b,0),outside),
            "end_arcs_outer_to_a":[walk(top(inner,h),outside) for h in [0,1]],
            "complementary_spanning_arc":strip,
            "id_format":"[tetrahedron, boundary_face, first_local_vertex, second_local_vertex]",
            "external_curve_recipe":"other boundary of a regular neighborhood of a_start, a_end and the joined arc reaching between them; use the surface framing",
            "external_word_up_to_inversion_and_conjugacy":"[a, lambda^±1]"}
def load(p):return json.loads(pathlib.Path(p).read_text())
def jsonout(z):
    if isinstance(z,F):return str(z)
    raise TypeError(z)
def run(V,link,charts):
    M=Mesh(V["pairings"]);ref,patch=refinement(charts["charts"][1])
    up=cusp_collar(M,V,link,ref)
    outside=handle(M,up)
    T=regina.Triangulation3();T.newTetrahedra(len(M.G))
    for i,row in enumerate(M.G):
        for j,a in enumerate(row):
            if a and T.tetrahedron(i).adjacentSimplex(j) is None:
                k,p=a;T.tetrahedron(i).join(j,T.tetrahedron(k),regina.Perm4(*p))
    assert T.isValid() and T.isConnected() and T.isOrientable() and not T.isIdeal()
    assert T.countBoundaryComponents()==1 and T.boundaryComponent(0).eulerChar()==-2
    assert T.eulerCharTri()==-1
    # Meridional circle is the outer cuff of the attached pair of pants.
    # This data gives framed port geometry, not just three homology labels.
    data={"tetrahedra":T.size(),"boundary_euler":-2,"euler":-1,"new_tetrahedra":len(M.G)-len(V['pairings']),"bearing":"H(K(11)) local control, not certified closed sphere",
        "homology_by_amalgamation":"Z^2 in degree one; outer cuff relates a+b with the meridian",
        "pairings":M.G,"ports":marked_ports(outside,up),"refined_cusp_triangles":len(patch),"handle_boundary_faces":[[list(k),f] for k,f in outside]}
    print({k:v for k,v in data.items() if k not in ('pairings','handle_boundary_faces','ports')},file=sys.stderr)
    return data
if __name__=='__main__':
    print(json.dumps(run(*map(load,sys.argv[1:4])),default=jsonout,separators=(',',':')))
