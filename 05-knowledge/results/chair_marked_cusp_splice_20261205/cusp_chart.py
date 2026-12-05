"""Exact marked cusp charts from SnapPy ideal pairings + meridian/longitude weights.
Needs SymPy. Produces rational PL coordinates, without using hyperbolic cusp shapes.
The chart is accepted only after an oriented area/degree check.
"""
from fractions import Fraction as F
from collections import defaultdict
import json,pathlib,sys
from sympy import Matrix
from sympy.polys.matrices import DomainMatrix

CORNERS=((1,2,3),(0,3,2),(3,0,1),(2,1,0))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(a,k):return tuple(x*k for x in a)
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def act(A,p):return tuple(sum(x*y for x,y in zip(a,p)) for a in A)
def binv(A):
    a,b=A[0];c,d=A[1];w=a*d-b*c
    return tuple(tuple(x/w for x in u) for u in ((d,-b),(-c,a)))
def st(p):return [str(x) for x in p]
def subdiv(Face):
    out=[]
    for f,(verts,edges,pts,labels,by) in enumerate(Face):
        h=('face',f); coord=scale(tuple(map(sum,zip(*pts))),F(1,3)); bc=scale(tuple(map(sum,zip(*by))),F(1,3))
        for j in range(3):
            k=(j+1)%3;e,s=edges[j]
            v,w=verts[j],verts[k];V,W=pts[j],pts[k]; m=('edge',e); M=scale(add(V,W),F(1,2)); bm=scale(add(by[j],by[k]),F(1,2))
            r=('rad',f,j);rr=('rad',f,k);o=('mid',f,j)
            out.append(([('old',v),m,h],[(('half',e,0 if s==1 else 1),s),(o,1),(r,-1)],[V,M,coord],labels,[by[j],bm,bc]))
            out.append(([m,('old',w),h],[(('half',e,1 if s==1 else 0),s),(rr,1),(o,-1)],[M,W,coord],labels,[bm,by[k],bc]))
    return out
def harmonize(Face):
    vs={z for v,_,_,_,_ in Face for z in v}
    idx={v:i for i,v in enumerate(sorted(vs,key=repr))}
    n=len(vs);E=set();L=[[0]*n for _ in range(n)];b=[[F(0),F(0)] for _ in vs]
    for v,es,P,_,_ in Face:
        for j,(e,s) in enumerate(es):
            if e in E:continue
            E.add(e);k=(j+1)%3;a,c=idx[v[j]],idx[v[k]]
            if a==c:continue
            r=sub(P[k],P[j])
            L[a][a]+=1;L[c][c]+=1;L[a][c]-=1;L[c][a]-=1
            b[a]=add(b[a],r);b[c]=sub(b[c],r)
    LL=DomainMatrix.from_Matrix(Matrix([r[1:] for r in L[1:]])); num,den=LL.inv_den(); a=(num.to_Matrix()*Matrix(b[1:]))/int(den)
    q=[(F(0),F(0))]+[tuple(F(x) for x in r) for r in a.tolist()]
    return [(v,es,[add(x,q[idx[z]]) for x,z in zip(P,v)],l,B) for v,es,P,l,B in Face]

def mk(doc,cusp):
    g=doc['tetrahedron_face_pairings']
    cv,raw=doc['tetrahedron_peripheral_curves']
    N=len(g)
    assert len(raw)==4*N and not any(any(raw[4*i+k]) for i in range(N) for k in (1,3))
    S=[(i,v) for i in range(N) for v in range(4) if cv[i][v]==cusp]
    D={(i,v,z):(i,v,z) for i,v in S for z in CORNERS[v]}
    def root(a):
        while D[a]!=a:
            D[a]=D[D[a]];a=D[a]
        return a
    def union(a,b):D[root(a)]=root(b)
    def pair(i,v,w):
        j=g[i][0][w];p=g[i][1][w]
        return j,p[v],p[w],p
    for i,v in S:
        for w in CORNERS[v]:
            j,x,y,p=pair(i,v,w)
            for z in CORNERS[v]:
                if z!=w:union((i,v,z),(j,x,p[z]))
    ix={v:i for i,v in enumerate(sorted(set(map(root,D))))}
    corner=lambda i,v,z:ix[root((i,v,z))]
    sd=lambda v,w:tuple((CORNERS[v][k],CORNERS[v][(k+1)%3]) for k in range(3) if CORNERS[v][(k+2)%3]==w)[0]
    def curve(i,v,w):return tuple(raw[i*4+k][4*v+w] for k in (0,2))
    W=lambda i,v,w:scale(curve(i,v,w),F(1))
    dim=len(ix);L=[[0]*dim for _ in range(dim)];rhs=[[F(0),F(0)] for _ in range(dim)]
    rep=[]
    for i,v in S:
        assert [sum(curve(i,v,w)[k] for w in CORNERS[v]) for k in range(2)]==[0,0]
        for w in CORNERS[v]:
            j,x,y,p=pair(i,v,w)
            za,zb=sd(v,w);zc,zd=sd(x,y)
            assert (p[za],p[zb])==(zd,zc)
            assert curve(i,v,w)==scale(curve(j,x,y),-1)
            if (i,v,w)>(j,x,y):continue
            rep.append((i,v,w))
            a,b=corner(i,v,za),corner(i,v,zb)
            if a==b:continue
            L[a][a]+=1;L[b][b]+=1;L[a][b]-=1;L[b][a]-=1
            k=W(i,v,w)
            rhs[a]=add(rhs[a],k);rhs[b]=sub(rhs[b],k)
    assert dim-len(rep)+len(S)==0
    lin=Matrix([r[1:] for r in L[1:]])
    sol=lin.inv()*Matrix(rhs[1:]) if dim>1 else []
    q=[(F(0),F(0))]+[tuple(F(e) for e in row) for row in sol.tolist()] if dim>1 else [(F(0),F(0))]
    lift={}
    for i,v in S:
        a,b,c=CORNERS[v];j,k,l=[corner(i,v,w) for w in (a,b,c)]
        f=q[j];h=add(q[k],W(i,v,c));m=sub(q[l],W(i,v,b))
        assert sub(m,h)==add(sub(q[l],q[k]),W(i,v,a))
        lift[i,v]={a:f,b:h,c:m}
    # Integrate barycenter-to-barycenter displacements on both *actual* normal cycles.
    def point(i,v,z):return lift[i,v][z]
    def cent(i,v):return scale(tuple(map(sum,zip(*lift[i,v].values()))),F(1,3))
    period=[(F(0),F(0)),(F(0),F(0))]
    for i,v,w in rep:
        j,x,y,p=pair(i,v,w);z,k=sd(v,w)
        d=sub(point(i,v,z),point(j,x,p[z]))
        assert d==sub(point(i,v,k),point(j,x,p[k])) and all(t.denominator==1 for t in d)
        edge=sub(add(cent(j,x),d),cent(i,v))
        for s,f in enumerate(curve(i,v,w)):period[s]=add(period[s],scale(edge,f))
    # The raw flow convention may orient both cycles oppositely. Keep the
    # sign picked by this actual outgoing-side convention on both charts.
    assert abs(det(*period))==1,(period,cusp)
    frame=binv(tuple(zip(*period)))
    assert [act(frame,p) for p in period]==[(1,0),(0,1)]
    Fac=[]
    for (i,v),mp in lift.items():
        z=[act(frame,a) for a in mp.values()]
        es=[]
        for w in [CORNERS[v][2],CORNERS[v][0],CORNERS[v][1]]:
            j,x,y,_=pair(i,v,w); es.append((min((i,v,w),(j,x,y)),1 if (i,v,w)<(j,x,y) else -1))
        Fac.append(([corner(i,v,r) for r in mp],es,z,(i,v),[(F(1),F(0),F(0)),(F(0),F(1),F(0)),(F(0),F(0),F(1))]))
    for depth in range(3):
        areas=[det(sub(P[1],P[0]),sub(P[2],P[0])) for _,_,P,_,_ in Fac]
        assert abs(sum(areas))==2,(cusp,sum(areas))
        if all(x>0 for x in areas) or all(x<0 for x in areas):break
        if depth==2:raise AssertionError((cusp,areas))
        Fac=harmonize(subdiv(Fac))
    # Chair-style coarsening test: retain only as much dyadic position data
    # as the exact signed areas permit. Shared vertices round as one orbit.
    base={}
    for vv,_,P,_,_ in Fac:
        for v,p in zip(vv,P):
            z=tuple(t % 1 for t in p)
            assert base.setdefault(v,z)==z
    for depth_bits in range(3,65):
        d=1<<depth_bits
        shift={v:tuple(F(round(t*d),d)-t for t in z) for v,z in base.items()}
        G=[(vv,ee,[add(p,shift[v]) for p,v in zip(P,vv)],ls,B) for vv,ee,P,ls,B in Fac]
        second=[det(sub(P[1],P[0]),sub(P[2],P[0])) for _,_,P,_,_ in G]
        if all(a*b>0 for a,b in zip(areas,second)):
            assert sum(areas)==sum(second)
            areas=second;Fac=G;break
    else:raise AssertionError("dyadic rounding guard did not accept at the configured depths")
    ids={};faces=[];E=defaultdict(list)
    for vv,ee,P,(i,v),B in Fac:
        for z in vv:ids.setdefault(z,len(ids))
        for j,(e,s) in enumerate(ee):E[e].append((ids[vv[j]],ids[vv[(j+1)%3]],P[j],P[(j+1)%3],s))
        faces.append({"tet":i,"ideal_vertex":v,"corners":CORNERS[v],"vertices":[ids[k] for k in vv],"lift":[st(a) for a in P],"barycentric":[st(a) for a in B]})
    for ((a,b,x,y,s),(c,d,w,z,t)) in E.values():
        assert (a,b,s)==(d,c,-t) and sub(x,z)==sub(y,w) and all(t.denominator==1 for t in sub(x,z))
    assert len(ids)-len(E)+len(Fac)==0
    return {"cusp":cusp,"vertices":len(ids),"edges":len(E),"triangles":len(Fac),"subdivision_depth":depth,"accepted_dyadic_bits":depth_bits,
        "old_meridian_longitude_periods":[st(p) for p in period],
        "normalized_periods":[[1,0],[0,1]],
        "twice_signed_areas":[str(z) for z in areas],
        "lifted_triangles":faces}
def one(p):
    doc=json.loads(p.read_text())
    count=max(max(a) for a in doc['tetrahedron_peripheral_curves'][0])+1
    out={"source":p.name,"charts":[mk(doc,s) for s in range(count)]}
    return out
if __name__=="__main__":
    print(json.dumps(one(pathlib.Path(sys.argv[1])),indent=2))
