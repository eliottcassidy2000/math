"""Literal collar/cap pieces for Khovanov exotic-sphere paper, (2.3).
This does NOT triangulate the rest of the closed manifold.
Usage: python caps.py outdir
"""
import hashlib, itertools as it, json, pathlib, sys
def mm(a,b):return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
id2=[[1,0],[0,1]]
def T(k,e):return [[e*k,e],[-e,0]]
def walks(a,b):
    for ss in it.combinations(range(a+b),a):
        s=set(ss);i=j=0;path=[(0,0)]
        for k in range(a+b):
            i+=k in s;j+=k not in s;path.append((i,j))
        yield path
def product(F,G,z):
    return sorted({tuple(sorted(z(f[i],g[j]) for i,j in w))
       for f in F for g in G for w in walks(len(f)-1,len(g)-1)})
def closure(fac):
    C=[set() for _ in range(len(fac[0]))]
    for f in fac:
        for k in range(1,len(f)+1):C[k-1].update(it.combinations(f,k))
    return [sorted(xs) for xs in C]
def rank(va):
    piv={}
    for a in va:
        while a:
            i=a.bit_length()-1
            if i in piv:a^=piv[i]
            else:piv[i]=a;break
    return len(piv)
def betti(C,B=None):
    if B is None:B=[[] for _ in C]
    C=[[f for f in c if f not in b] for c,b in zip(C,map(set,B))]
    ranks=[0]
    for k in range(1,len(C)):
        ix={f:i for i,f in enumerate(C[k-1])}
        def vector(f):
            z=0
            for i in range(len(f)):
                g=f[:i]+f[i+1:]
                if g in ix:z^=1<<ix[g]
            return z
        ranks.append(rank(vector(f) for f in C[k]))
    ranks.append(0)
    return [len(c)-ranks[k]-ranks[k+1] for k,c in enumerate(C)]
def cycle(L):return sorted(tuple(sorted((i,(i+1)%L))) for i in range(L))
def oriented_manifold_boundary(F):
    index={}
    for i,f in enumerate(F):
        for j in range(len(f)):index.setdefault(f[:j]+f[j+1:],[]).append((i,(-1)**j))
    G=[[] for _ in F]; border=[]
    for f,star in index.items():
        assert len(star) in (1,2)
        if len(star)==1:border.append(f);continue
        (i,a),(j,b)=star
        G[i].append((j,-a*b));G[j].append((i,-a*b))
    q=[0];S={0:1}
    for i in q:
        for j,s in G[i]:
            sign=s*S[i]
            if j in S:assert S[j]==sign
            else:S[j]=sign;q.append(j)
    assert len(S)==len(F)
    return sorted(border)
def torus_cycle(tris):
    result=[]
    for f in tris:
        p=[(z//3,z%3) for z in f]
        def unwrap(i):
            z=[u[i] for u in p]
            return [3 if a==0 else a for a in z] if set(z)=={0,2} else z
        x,y=unwrap(0),unwrap(1)
        d=(x[1]-x[0])*(y[2]-y[0])-(x[2]-x[0])*(y[1]-y[0])
        assert abs(d)==1
        result.append(d)
    b={}
    for f,s in zip(tris,result):
        for i in range(3):
            r=f[:i]+f[i+1:];b[r]=b.get(r,0)+(-1)**i*s
    assert not any(b.values())
    return result
records=[
 (0,[2,1,2,1],[1,-1,1,1],['03','06','57','05']),
 (1,[1,2,1,2],[1,1,-1,1],['13','23']),
 (2,[1,1,1],[1,-1,1],['14','17','46']),
 (3,[0,0],[1,-1],['24','25'])]
def main(out):
    out.mkdir(parents=True,exist_ok=True);summary=[]
    torus=product(cycle(3),cycle(3),lambda i,j:3*i+j); torori=torus_cycle(torus)
    assert len(torus)==18
    for i,ks,sgns,interfaces in records:
        L=3*len(ks);c=2*L
        q=id2;mats=[q];phase=[]
        for k,e in zip(ks,sgns):
            for w in (T(k,e),id2,id2):q=mm(w,q);mats.append(q);phase.append(w)
        assert q==id2
        # Disk = fan on the inner ring plus a triangulated annular collar.
        fan=[tuple(sorted((c,j,(j+1)%L))) for j in range(L)]
        ann=[]
        for j in range(L):
            n=(j+1)%L
            ann.extend([tuple(sorted((j,n,n+L))),tuple(sorted((j,n+L,j+L)))])
        vertex=lambda x,y:(c+1)*x+y
        F=product(torus,fan+ann,vertex);cap=product(torus,fan,vertex)
        Fb=product(torus,[tuple(v+L for v in r) for r in cycle(L)],vertex)
        B=closure(Fb);B.append([])
        assert Fb==oriented_manifold_boundary(F)
        C=closure(F)
        b,brel=betti(C),betti(C,B)
        assert b==[1,2,1,0,0] and brel==[0,0,1,2,1]
        assert betti(B[:4])==[1,3,3,1]
        assert (len(cap),len(F),len(Fb))==(108*L,324*L,54*L)
        core=lambda z,s:[[s*e,[vertex(x,z) for x in f]] for e,f in zip(torori,torus)]
        dst=out/f'polygon-{i}.json'
        doc={"polygon":i,"paper_slots":interfaces,"transport_matrices_at_oriented_subintervals":phase,
             "transported_bases":mats,"marking_note":"Cyclic ring order is expanded transition order (2.3); auxiliary bases are not additional physical slots.",
             "meridian_outer_loop":[vertex(0,L+j) for j in range(L)],
             "fiber_1":[vertex(3*j,L) for j in range(3)],
             "fiber_2":[vertex(j,L) for j in range(3)],
             "markings":{"fiber_trivialization":"constant first product coordinate; disk factor fixes the product framing",
                 "core":core(c,1),"negative_parallel":core(0,-1)},
             "cap_facets":cap,"facet_list":F,"outer_boundary_facets":Fb}
        dst.write_text(json.dumps(doc,separators=(',',':'))+'\n')
        summary.append({"polygon":i,"cap_facets":len(cap),"collared_facets":len(F),"boundary_tetrahedra":len(Fb),
              "absolute_betti_F2":b,"relative_betti_F2":brel,"f_vector":[len(q) for q in C],
              "sha256":hashlib.sha256(dst.read_bytes()).hexdigest()})
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main(pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "generated-caps"))
