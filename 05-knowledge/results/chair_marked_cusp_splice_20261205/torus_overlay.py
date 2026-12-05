"""Exact common refinement of two straight marked torus grids.
A maps source coordinates to target coordinates. Only the grids are
triangulated here, not an arbitrary cusp exterior or its chart.
"""
from fractions import Fraction as Q
from itertools import product
from math import floor
import json, sys

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def sub(a,b):return add(a,neg(b))
def times(a,k):return tuple(x*k for x in a)
def cross(a,b):return a[0]*b[1]-a[1]*b[0]
def turn(a,b,c):return cross(sub(b,a),sub(c,a))
def effect(A,v):return tuple(sum(x*y for x,y in zip(r,v)) for r in A)
def mod(v):return tuple(x-floor(x) for x in v)
def edges(p):return zip(p,p[1:]+p[:1])
def area2(p):return sum(cross(a,b) for a,b in edges(p))
def clip(poly,a,b):
    out=[]
    for u,v in edges(poly):
        f,g=turn(a,b,u),turn(a,b,v)
        if f>=0:out.append(u)
        if f*g<0:out.append(add(u,times(sub(v,u), f/(f-g))))
    return list(dict.fromkeys(out))
def cell(i,j,n):
    a,b,c,d=((Q(x,n),Q(y,n)) for x,y in ((i,j),(i+1,j),(i+1,j+1),(i,j+1)))
    return [(a,b,c),(a,c,d)]
def strp(u):return [str(x) for x in u]
def construct(A,n=3):
    a,b=A[0];c,d=A[1];det=a*d-b*c
    assert abs(det)==1 and n>=3
    inv=((d*det,-b*det),(-c*det,a*det))
    overlay=[]
    for i,j in product(range(n),repeat=2):
        for k,C in enumerate(cell(i,j,n)):
            mapped=[effect(A,x) for x in C]
            ranges=[range(floor(n*min(v)),floor(n*max(v))+1) for v in zip(*mapped)]
            for u,v in product(*ranges):
                for w,D in enumerate(cell(u,v,n)):
                    p=list(C)
                    for x,y in edges(D):
                        if not p:break
                        l,m=effect(inv,x),effect(inv,y)
                        if det<0:l,m=m,l
                        p=clip(p,l,m)
                    if len(p)>2 and area2(p)>0:
                        overlay.append((p,(i,j,k),(u%n,v%n,w),D))
    # Include boundary vertices from both sides of every overlay polygon.
    vs={mod(v) for p,_,_,_ in overlay for v in p}
    lifts={add(v,w) for v in vs for w in product((0,1),repeat=2)}
    ids={};out=[];sa={};ta={};edgecount={}
    def ident(v):
        v=mod(v)
        if v not in ids:ids[v]=len(ids)
        return ids[v]
    for p,C,D,target in overlay:
        ctr=tuple(sum(z,Q(0))/len(p) for z in zip(*p))
        for x,y in edges(p):
            k=next(j for j in range(2) if x[j]!=y[j])
            ts=sorted((z[k]-x[k])/(y[k]-x[k]) for z in lifts if not turn(x,y,z)
                and min(x[k],y[k])<=z[k]<=max(x[k],y[k]))
            assert ts[0]==0 and ts[-1]==1
            for s,t in zip(ts,ts[1:]):
                assert s<t
                U=add(x,times(sub(y,x),s));V=add(x,times(sub(y,x),t))
                f=[ctr,U,V];area=area2(f);assert area>0
                sau=tuple(ident(z) for z in f);assert len(set(sau))==3
                for ij in edges(list(sau)):
                    e=tuple(sorted(ij)); old=edgecount.setdefault(e,[0,0])
                    old[0]+=1; old[1]+=1 if ij==e else -1
                g=[effect(A,x) for x in f]
                assert all(turn(l,m,z)>=0 for l,m in edges(target) for z in g)
                sa[C]=sa.get(C,0)+area
                ta[D]=ta.get(D,0)+abs(area2(g))
                out.append({"vertices":sau,"source_lift":[strp(x) for x in f],
                   "source_triangle":C,"target_triangle":D,"target_lift":[strp(x) for x in g]})
    assert len(sa)==len(ta)==2*n*n
    assert set(sa.values())==set(ta.values())=={Q(1,n*n)}
    assert all(a==2 and b==0 for a,b in edgecount.values())
    assert len({tuple(sorted(f["vertices"])) for f in out})==len(out)
    assert len(ids)-len(edgecount)+len(out)==0
    def loop(axis):
        E=[x for x in ids if x[1-axis]==0]
        E=sorted(E,key=lambda z:z[axis]);assert E[0]==(0,0)
        for x,y in zip(E,E[1:]+E[:1]):
            assert tuple(sorted((ids[x],ids[y]))) in edgecount
        return {"vertices":[ids[z] for z in E],"target_winding":effect(A,(1,0) if axis==0 else (0,1))}
    return {"matrix":A,"determinant":det,"vertices":[strp(v) for v in ids],
        "triangles":out,"f_vector":[len(ids),len(edgecount),len(out)],
        "source_meridian":loop(0),"source_longitude":loop(1)}
if __name__=="__main__":
    recipes={"exchange":((0,1),(1,0)),"quarter-turn":((0,-1),(1,0)),
             "shear":((1,1),(0,1)),"signed-slip":((2,1),(1,1))}
    name=sys.argv[1] if len(sys.argv)>1 else "exchange"
    print(json.dumps(construct(recipes[name]),indent=2))
