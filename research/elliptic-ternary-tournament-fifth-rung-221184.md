# Fifth ordinary rung: 221184 and four regenerated central bits

The nine-point ternary wreath tournament now has ordinary tower orders
`81,324,432,1728,6912,221184`, centers `C3,C3,C2,C2,C2^2,C2^4`. The fifth rung is an exact finite-presentation calculation, continuing the fourth rung at [Kaczynski](https://github.com/eliottcassidy2000/math/blob/4fa1a1c7024863fa0729b590790dca629aba1ea8/research/elliptic-ternary-tournament-ordinary-aut-four-rungs.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/c4143ed5f3e254b70a5c9b3797147831f7790906/research/gauss-ternary-wreath-fourth-ordinary-aut-rung.md).

## A marked presentation of the fourth group

Write Q=<x,y | x^8=y^2=1,yxy=x^3> as before, acting on P of order27. Fourth rung G4=P semidirect K4. The complement is K4=V semidirect (C2 x Q), V=F2^3 with basis u,v,t, and c generates the extra C2. The only nontrivial actions on V are
`ctc^-1=t+u+v, xtx^-1=yty^-1=t+u`.
P is acted on via Q, so the kernel W of this action is <u,v,t,c>, of order16.

To derive this presentation, the over-Q automorphisms of the previous complement M semidirect Q consist of a cocycle f and one of two linear centralizers of J. Write the cocycle values in fixed-line/transverse coordinates f(x)=(a,h), f(y)=(b,h), where equality of the transverse coordinates is exactly the relation proven in the previous rung. Thus cocycles form V, with coordinate basis u,v,t. The nonidentity linear centralizer J adds h to both a,b (c action). Conjugation by the inner lift of q in Q sends a cocycle to q f(q^-1 s q)=f(s)+(s-1)f(q), where q acts here on M. For q=x or y the added term is h in the first coordinate of f(x) only. This gives the two remaining actions. The linear centralizer commutes with these Q lifts. Since the lift of Q is a homomorphism and acts faithfully on P, this is a semidirect presentation, not just an order calculation.

## Exact enumeration

P is characteristic as the unique normal Sylow3-subgroup. As in the fourth rung the complements are P-conjugate and C_P(K4)=1. Automorphisms preserving the complement restrict to an element of Q on P (self-normalizer), and conjugation by its lift accounts for that factor of 16. Thus only automorphisms of K4 inducing identity on Q remain to count. The action kernel W is characteristic relative to this quotient, so each image of u,v,t,c is chosen from W, each image of x,y from its corresponding 16-element coset. Check the presentation, then require that the first four images generate W. There are 64 possible kernel image sets before checking x,y; there are 512 compatible full image tuples. These give order 27*16*512=221184.

The center of G4 is <u,v>; both are commutators (from x,t and c,t). Its abelianization has basis t,c,x,y over F2, since all of P lies in the commutator. Central automorphisms of G4 are therefore precisely g->g f([g]) with arbitrary linear f:F2^4->F2^2, and those central in Aut(G4) are precisely the equivariant maps for the induced automorphism actions. Conjugation by P or Q is invisible on these two registers. Testing the 256 linear maps against the same 512 tuples gives 16 invariant maps, a four-dimensional space. One basis, as four column values in F2^2 encoded by u=1,v=2, is
`(3,0,0,0), (0,0,3,0), (0,0,0,3), (0,3,1,1)`.
Consequently Z(G5)=C2^4.

## Standalone Python replay

```python
from itertools import product
def enc(v,c,i,j): return v+8*c+16*i+128*j
def dec(g): return g&7,(g>>3)&1,(g>>4)&7,(g>>7)&1
def mul(g,h):
    v,c,i,j=dec(g); w,d,k,l=dec(h)
    if w&4: w ^= (3 if c else 0) ^ (1 if (i+j)&1 else 0)
    return enc(v^w,c^d,(i+(3 if j else 1)*k)&7,j^l)
inv=[next(h for h in range(256) if mul(g,h)==0) for g in range(256)]
def cj(g,h): return mul(mul(g,h),inv[g])
def pw(g,k):
    out=0
    for _ in range(k): out=mul(out,g)
    return out
def ab(g):
    v,c,i,j=dec(g)
    return (v>>2)+2*c+4*(i&1)+8*j
core=[]
for u,v,t,c in product(range(16),repeat=4):
    if any(pw(g,2) for g in (u,v,t,c)): continue
    if cj(u,v)!=v or cj(u,t)!=t or cj(v,t)!=t: continue
    if cj(c,u)!=u or cj(c,v)!=v or cj(c,t)!=mul(mul(t,u),v): continue
    s={0}
    for g in (u,v,t,c): s |= {mul(h,g) for h in s}
    if len(s)==16: core.append((u,v,t,c))
maps=[]
for u,v,t,c in core:
    for a,b in product(range(16),repeat=2):
        x,y=mul(a,16),mul(b,128)
        if pw(x,8) or pw(y,2) or cj(y,x)!=pw(x,3): continue
        if any(cj(g,h)!=h for g in (x,y) for h in (u,v,c)): continue
        if cj(x,t)!=mul(t,u) or cj(y,t)!=mul(t,u): continue
        maps.append(((u,v),list(map(ab,(t,c,x,y)))))
def apply(cols,b):
    a=0
    for i,z in enumerate(cols):
        if b>>i&1: a^=z
    return a
invariants=[f for f in product(range(4),repeat=4)
    if all(all(apply(f,b)==apply(z,a) for a,b in zip(f,cols))
           for z,cols in maps)]
assert (len(core),len(maps),len(invariants))==(64,512,16)
print(27*16*len(maps),len(invariants))
```

The result is exact, and the marked abelianization-to-center intertwiners are the relevant resource, not the mere number of tensor flattening states. The central dimension doubles here; whether this persists is a separate problem. In particular this finite ladder does not prove a Collatz equivalence or a nontrivial period loop.
