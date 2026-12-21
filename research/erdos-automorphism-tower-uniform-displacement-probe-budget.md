# A uniform displacement bank for the repeated-rank tower

This strengthens the [full-center displacement calculation](./automorphism-tower-kernel-full-center-and-characteristic-x-seam.md) in a different direction from the candidate-specific seven-column test. Choose one bank before knowing which nonzero bank vector a proposed quotient map will send the reference vector to. Demand that the bank span the old center at every nonseam vector and still see the seam. No claim about the residual extension equation or tower recurrence is made.

## The model and its exact lower bound

Write (E_0=V\oplus\langle x\rangle), with (\dim V=m>0), and (Z) of dimension (d), with named nonzero (z). On (E_0), the simultaneous displacement of the joint action kernel is exactly
```
(v,e) ↦ Bv + ec z,      B : V → Z arbitrary, c in F₂.
```
Indeed the pure T, u, z shears give all B with c=0 independently, and the inner X shear gives B=0,c=1. On the joint kernel displacements add under multiplication, since it acts trivially on Z and E; thus each such combination is an actual probe. The linked full-center calculation shows there are no other restrictions on these marked coordinates.

For r probes require that x have nonzero response and every v+ex with v≠0 have outputs spanning Z. Necessarily r≥d. Choose any binary functional λ on Z with λ(z)=1. The map v↦(λ(B_i v))_i must be injective by testing e=0, and the nonzero vector (c_i)_i cannot be in its image by testing e=1. Hence r≥m+1. In particular the seam has a one-probe price over the ordinary m bound in the large-bank regime.

For an upper bound, let s=max(d,m). Embed V linearly in F_(2^s), and choose a linear surjection π:F_(2^s)→Z. Probe with B_i(v)=π(b_i v) for a field basis (b_i), all c_i=0. At v≠0 these outputs span Z because multiplication by v is invertible. Append one pure seam probe. Therefore
```
max(d,m+1) ≤ r_min ≤ max(d,m)+1.
```
In particular r_min=m+1 for m≥d. The construction works for the actual marked displacement quotient, not merely a random matrix surrogate. It does not check every joint-kernel relation or guarantee liftability.

## When seven probes can absorb the seam

Set d=7 and identify Z with F_128 so that z corresponds to 1. In the square multiplication bank, combine the seven outputs as the linear map
```
a ↦ av + e Tr(ca),      a in F_128,
```
where Tr is the absolute field trace and c≠0. For v≠0 the e=0 map is invertible. At e=1 a nonzero kernel element must equal 1/v, and this element is in the kernel exactly when Tr(c/v)=1. Thus seven probes work in this family iff the inverse span of V has dimension <7. The response at x is nonzero because the trace pairing is nondegenerate.

In F₂[t]/(t⁷+t+1) encode coefficients by a binary integer. For V=span(1,t,t²), c=40 has Tr(c/v)=0 at all seven nonzero v. Restrict to subspaces for m=1,2. Thus the sharp uniform budget at d=7 is seven for m≤3 within the square multiplication family, and m+1 for m≥7. For m=4,5,6 seven using the square field multiplication bank are impossible by the census below. A separate non-field construction closes m=4 in the last section. This last exclusion is not a lower bound on other seven-probe designs.

## Exact inverse-span census

| m | rank 1 | rank 3 | rank 6 | rank 7 |
|---|---:|---:|---:|---:|
| 1 | 127 | 0 | 0 | 0 |
| 2 | 0 | 2667 | 0 | 0 |
| 3 | 0 | 0 | 7239 | 4572 |
| 4 | 0 | 0 | 0 | 11811 |
| 5 | 0 | 0 | 0 | 2667 |
| 6 | 0 | 0 | 0 | 127 |

Reproduction (Python 3, only integer arithmetic):
```python
from collections import Counter

def mul(a,b):
    c=0
    while b:
        if b&1: c^=a
        b>>=1
        a<<=1
        if a&128: a^=131
    return c
inv=[0]+[next(b for b in range(1,128) if mul(a,b)==1)
         for a in range(1,128)]
def trace(a):
    t=a
    for _ in range(6):
        a=mul(a,a)
        t^=a
    return t
assert all(trace(mul(40,inv[a]))==0 for a in range(1,8))
assert trace(mul(40,inv[8]))==1  # the seam is not the zero functional

def rank(xs):
    piv={}
    for x in xs:
        while x:
            k=x.bit_length()
            if k in piv: x^=piv[k]
            else:
                piv[k]=x
                break
    return len(piv)
spaces={frozenset([0])}
for m in range(1,7):
    spaces={S|frozenset(a^x for x in S)
            for S in spaces for a in range(1,128) if a not in S}
    print(m,sorted(Counter(rank(inv[x] for x in S)
                           for S in spaces).items()))
```
The enumeration starts at the zero space and adjoining one outside vector gives precisely every one-dimensional extension; sets remove all duplicate bases. The small cases exhibit the same distinction as marked tiling probes: reading a chosen row and choosing one bank that works on every possible row are different optimization problems.

## Non-field seven-probe witness at m=4

The unrestricted rank-four case closes: seven probes are optimal. Encode the seven columns of each basis matrix by binary integers (the output z is the low bit); the seam matrix J has column list (1,0,0,0,0,0,0). The following certificate checks all 32 matrices in the augmented five-dimensional space. Only 0 and J are singular. In particular the negative field census does not extend to arbitrary banks.

```python
from collections import Counter
A=[(91,38,44,64,29,99,58),(8,109,28,29,24,66,81),
   (56,12,7,13,36,86,18),(101,27,122,92,124,81,49)]
ranks=Counter()
for n in range(16):
    for e in range(2):
        cols=[e,0,0,0,0,0,0]
        for i,row in enumerate(A):
            if n>>i&1:
                cols=[x^y for x,y in zip(cols,row)]
        r=rank(cols)  # rank() above
        assert r==(7 if n else e)
        ranks[r]+=1
assert ranks=={0:1,1:1,7:30}
```

For m=5,6 the unrestricted gap is still seven versus eight.
