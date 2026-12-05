"""Exact common refinement on actual marked cusp tori.
This exports a boundary splice; does not retriangulate the adjoining volumes.
"""
from fractions import Fraction as Q
from itertools import product
from math import floor,ceil
from collections import defaultdict
import json,sys,pathlib
from torus_overlay import add,sub,times,cross,turn,effect,clip,mod,edges,area2,strp

def make(L,R,a,b,A=((0,1),(1,0))):
    LL=L["charts"][a]["lifted_triangles"];RR=R["charts"][b]["lifted_triangles"]
    assert L["charts"][a]["normalized_periods"]==R["charts"][b]["normalized_periods"]==[[1,0],[0,1]]
    det=A[0][0]*A[1][1]-A[0][1]*A[1][0]
    assert det==-1
    def coords(f):return [tuple(Q(x) for x in v) for v in f['lift']]
    P=[[effect(A,v) for v in coords(f)] for f in LL]
    Qs=[coords(f) for f in RR]
    def ccw(p):return p if area2(p)>0 else p[::-1]
    def box(p):return [(min(v),max(v)) for v in zip(*p)]
    boxesP,boxesQ=list(map(box,P)),list(map(box,Qs))
    overlay=[]
    for i,p in enumerate(P):
        for j,q in enumerate(Qs):
            ranges=[range(ceil(lo-hi2),floor(hi-lo2)+1) for (lo,hi),(lo2,hi2) in zip(boxesP[i],boxesQ[j])]
            for k in product(*ranges):
                r=[add(x,k) for x in q];s=ccw(p)
                for x,y in edges(ccw(r)):
                    if not s:break
                    s=clip(s,x,y)
                if len(s)>2 and area2(s)>0:overlay.append((s,i,j,r))
    inv=((A[1][1]//det,-A[0][1]//det),(-A[1][0]//det,A[0][0]//det))
    def bary(p,a):
        x,y,z=p;v=cross(sub(y,x),sub(z,x))
        t=cross(sub(a,x),sub(z,x))/v
        u=cross(sub(y,x),sub(a,x))/v
        l=(1-t-u,t,u);assert min(l)>=0
        return l
    def mix(t,B):
        return tuple(sum(a*b for a,b in zip(t,v)) for v in zip(*B))
    BL=[[tuple(Q(x) for x in j) for j in t["barycentric"]] for t in LL]
    BR=[[tuple(Q(x) for x in j) for j in t["barycentric"]] for t in RR]
    out=[];ids={};sa=[0]*len(P);ta=[0]*len(Qs);es=defaultdict(list)
    def ident(X):return ids.setdefault(mod(X),len(ids))
    def ref(f,i,j,p,q):
        w=[ident(x) for x in f];assert len(set(w))==3
        for a,b in edges(w):
            es[tuple(sorted((a,b)))].append((a,b))
        v=area2(f);assert v>0
        sa[i]+=v;ta[j]+=v
        out.append({"vertices":w,"target_lift":[strp(x) for x in f],
            "source_ideal_corner":[LL[i]["tet"],LL[i]["ideal_vertex"]],
            "target_ideal_corner":[RR[j]["tet"],RR[j]["ideal_vertex"]],
            "source_barycentric":[strp(mix(bary(p,z),BL[i])) for z in f],
            "target_barycentric":[strp(mix(bary(q,z),BR[j])) for z in f]})
    for p,i,j,r in overlay:
        c=tuple(sum(v,Q(0))/len(p) for v in zip(*p))
        for x,y in edges(p):ref([c,x,y],i,j,P[i],r)
    assert all(len(v)==2 and v[0]==v[1][::-1] for v in es.values())
    assert sa==[abs(area2(p)) for p in P] and ta==[abs(area2(q)) for q in Qs]
    assert sum(sa)==2
    assert len(ids)-len(es)+len(out)==0
    assert len({tuple(sorted(t["vertices"])) for t in out})==len(out)
    return {"scope":"Actual cusp common refinement, not adjoining tetrahedral volumes",
        "source_name":L["source"],"source_cusp":a,"target_name":R["source"],"target_cusp":b,"peripheral_matrix":A,
        "source_orientation":str(area2(coords(LL[0]))>0),"target_orientation":str(area2(coords(RR[0]))>0),
        "f_vector":[len(ids),len(es),len(out)],"overlay_cells":len(overlay),
        "vertices":[strp(v) for v in ids],"triangles":out}
if __name__=="__main__":
    L,R=[json.loads(pathlib.Path(p).read_text()) for p in sys.argv[1:3]]
    print(json.dumps(make(L,R,0,0),separators=(',',':')))
