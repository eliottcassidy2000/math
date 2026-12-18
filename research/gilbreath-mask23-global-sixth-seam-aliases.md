# Mask 23 globally loses the signed seam, and permits a pinned exact-real repair

The [small-drift sixth-row decoder](https://github.com/eliottcassidy2000/math/blob/b041c41820ad17c961b3b9930fca8b8886b1411c/research/gilbreath-real-sixth-row-seam-decoder-and-wheel-margin.md) distinguishes sign on its stated chamber. Outside that chamber there are exact aliases, even when **all eight** entries are kept. In fact phases 2 and 4 are necessary and sufficient to recover the whole row on the unrestricted real seam model. A nontrivial pinned common-shift repair can preserve the entire physical sixth row if allowed to use those aliases. This is a real difference-triangle result; it does not say that the repair also passes a prescribed prime wheel.

## Global seam map

Scale the height difference to 1 and let t be the next block's low level minus the current low level in these units. In little-endian mask 23, the row is

    (1,1,x,y,z,z,y,x).

For t≤−2 put x=|t+3|; for t≥0 put x=|t−1|. On these outer rails y=x, z=1. For −2≤t≤0 put x=|t+1|. There

    z=|1−2x|,   y=x for x≤1/2,   y=|3x−2| for x≥1/2.

The formulas agree at t=−2 and 0. On an open interior rail, z<1 unless t=−1; at t=−1, x=0 and y=0, so the outside formula gives the same answer. Thus x and z suffice even at the joints. No single phase suffices: x has equal readings on inner and outer rails with 0<x<1 and different z; z is constant across all outer rails; and every possible central y is also taken somewhere on the outer rails, where z is different. The first two phases are constant. In particular the inner rails reflect by t↦−2−t, and an outer row with 0<x<1 has four aliases t=−3±x,1±x. At x=0 it has the three aliases −3,−1,1.

Here is an exact piecewise-affine check. It splits a live interval whenever a gate changes sign, carries the resulting integer affine coefficients, and compares on the common refinement of the formula and gate breakpoints. Testing two rational interior points on every refined interval determines an affine function, and continuity handles endpoints. The unbounded end intervals are treated directly by sampling two finite rational interior points after the exact gate splits.

~~~python
from fractions import Fraction as F
from itertools import pairwise
NEG,POS=float("-inf"),float("inf")
def samples(l,r):
    if l==NEG and r==POS: return F(0),F(1)
    if l==NEG: return r-1,r-2
    if r==POS: return l+1,l+2
    return (2*l+r)/3,(l+2*r)/3

def folded_phase(i):
    row=[[(NEG,POS,(23>>((i+j)%8))&1,(i+j)//8)] for j in range(7)]
    for _ in range(6):
        nxt=[]
        for A,B in pairwise(row):
            V=[]
            for l0,r0,c0,m0 in A:
                for l1,r1,c1,m1 in B:
                    l,r=max(l0,l1),min(r0,r1)
                    if l>=r: continue
                    c,m=c1-c0,m1-m0
                    zero=F(-c,m) if m else POS
                    for a,b in [(l,zero),(zero,r)] if l<zero<r else [(l,r)]:
                        s=1 if c+m*samples(a,b)[0]>=0 else -1
                        V.append((a,b,s*c,s*m))
            nxt.append(V)
        row=nxt
    return row[0]

def target(t):
    if t<=-2:
        x=abs(t+3); y,z=x,1
    elif t>=0:
        x=abs(t-1); y,z=x,1
    else:
        x=abs(t+1); z=abs(1-2*x)
        y=x if x<=F(1,2) else abs(3*x-2)
    return (1,1,x,y,z,z,y,x)

joints={NEG,POS,F(-3),F(-2),F(-5,3),F(-3,2),F(-1),F(-1,2),F(-1,3),F(0),F(1)}
for i in range(8):
    pieces=folded_phase(i)
    cuts=sorted(joints|{x for l,r,_,_ in pieces for x in (l,r)})
    for l,r in pairwise(cuts):
        for t in samples(l,r):
            c,m=next((c,m) for a,b,c,m in pieces if a<t<b)
            assert c+m*t==target(t)[i]
~~~

## A pinned nontrivial exact-real repair

Take even integer nominal drift h and even height difference Δ with 0<h<Δ. The four physical seam drifts producing exactly its nominal row are

    h, 2Δ−h, −2Δ−h, −4Δ+h.

Use the same pinned boundary variables z_i as in the common-shift model, so that a repaired drift is d_i'=h+2Δ²_z(i), where Δ²_z(i)=z_(i+2)−2z_(i+1)+z_i. (The subscript distinguishes this second difference from the height difference Δ.) Put a=Δ−h, b=2Δ, and choose positive integers r,s with ra=sb. Use consecutive accelerations consisting of r copies of +a, then 2s copies of −b, then r copies of +a, and zero outside that finite interval.

Start z and its first difference at zero. The acceleration has total zero and vanishing first moment by reflection symmetry, so both z and its first difference end back at zero. The pulse is nonnegative: the initial rising block and the first half of the middle block give nonnegative velocities; the second half is its reflected negative, and z retraces to zero. All repaired drifts are h, 2Δ−h, or −4Δ+h, three of the exact aliases. Since the perturbation is finite, a sufficiently high initial low level makes every repaired gap positive. Every existing sixth-row window sees at most one seam, so the **whole** sixth row stays exactly equal to the nominal row, not just its parity or aggregate. For Δ=4,h=2 the acceleration is (2,2,2,2,−8,−8,2,2,2,2).

Thus the small-chamber hypothesis in pinned rigidity is essential. This gives no actual consecutive-prime witness and no mechanism for preserving both arbitrary modular tests and the pinned real row simultaneously.
