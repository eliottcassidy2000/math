# Gilbreath cap three: exact certificates by sweeping the marked sites

Start from [Kaczynski's Lucas interval rigidity](https://github.com/eliottcassidy2000/math/commit/c8275767cd0f4728c4504ca8832efb25c0b3f489). In a cone of width n≥2 capped at 3, fix the top parity word. Let a−1 be its last nonzero XOR-difference row, with a=1 for the all-zero word. Put s=n−a and write z_i=1 for the extreme values 0,3 and z_i=0 for 1,2. With fixed parity any independent assignment of the z_i is realizable. The high bit of the apex is the XOR of the products over intervals [j,j+a−1] with j a binary submask of s. The low bit is already known. This note computes the exact high-bit polynomial after arbitrary top marks have been disclosed, without listing the selected starts. The [atlas's local-edit/read distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) matters: a certificate on a partially revealed cone is not the same as a test on its fully observed history.

## The marked-start sweep

Let F_s(x) be the parity of the number of submasks j≤x. For x<0 it is zero; for s=0 and x≥0 it is one. Otherwise let b be the least set bit of s, and set q=⌊x/b⌋. Then

    F_s(x) = 1  iff  q is even and q is a submask of s/b.

Indeed the selected starts come in pairs (t,t+b), where t has the b-bit clear and is a submask of s−b. There is no other selected start between the members of a pair, since all selected starts are multiples of b. Completed pairs cancel; only the b-wide block beginning at the first member of an unfinished pair contributes. Thus the parity on a half-open band [L,R) is F_s(R−1) XOR F_s(L−1). This includes starts past s without a special case.

Classify each position as known zero, known one, or free. Keep only the k sites which are not known ones. A marked site i enters the moving interval precisely for starts in [i−a+1,i+1), clipped to [0,s+1). Cut the start line at the endpoints of these bands. On each of at most 2k+1 resulting bands, the set of covered marks is constant. Drop a band if its parity read is zero or if it covers a known zero. Otherwise toggle the monomial on the free positions it covers. Since those are an interval in their sorted free-position list, the monomial key is just its two free-rank endpoints, or the empty key for 1. Toggle equal keys rather than keeping duplicate intervals.

The resulting polynomial is exactly the high bit on every completion. Square-free monomials form a basis for Boolean functions over F₂ (subset Möbius inversion); hence the apex is forced cold precisely when no key remains. Exactly the empty key means forced hot. Any other nonempty set of keys means both high-bit values occur. Given the parity-derived a and a sparse list of the k marks, sorting the events and reading sorted zero/free lists gives O(k log(k+2)) word operations and O(k+1) space, using two submask tests per band. The cost of obtaining a from the top parity word is separate. Sites known one can be left implicit.

The earlier cap (0,{1,3},{1,3},0) has a=3, s=1 and free positions 1 and 2. Neither interval has a forced zero, but each reads the same monomial z₁z₂, so the exact apex is cold. A long all-extreme run [L,R] on a completely observed input contributes just the parity of starts in [L,R−a+1]; add these contributions over runs of length at least a. In particular the two boundary tests replace per-start inspection. This use of cancellation differs from counting hits.

## A minimum certificate if only zeros can be cited

Suppose the certificate may disclose only known nonextreme sites (zeros); all other sites remain free. The apex is forced cold exactly when the disclosed zeros hit **every** selected interval. Otherwise any surviving interval is a distinct monomial with coefficient one, so some completion is hot.

Among any available zero sites, an optimal such certificate is found by taking the earliest-ending interval not yet hit and choosing the rightmost available zero in it. If none exists, no certificate of this restricted type exists. The exchange proof: replace the point used for this first interval by the greedy point. Any later-ending interval that used the displaced point starts at or to its left and ends at or beyond the greedy point. Repeat. The symmetric latest-starting/leftmost procedure has the same optimum. Arbitrary mixed certificates can be smaller, as the cap example above shows. For the already certified 42-site cone with a=36, the four starts 0,2,4,6 have common intersection [6,35]. A known zero there would need just one mark; if all intervals are hit but there is no zero in the common intersection, two suffice: the rightmost available zero left of 6 and the leftmost available zero right of 35 cover every interval that has a zero. This is a bound on that certificate, not an assertion about which sites were known in the replay.

## What still needs a proof about primes

This is a deterministic certificate once the cap-three window and partial marks are supplied. It does not show such a cap window exists at every depth or that the prime-derived marks force coldness. For any fixed top parity word one can make the high bit hot by setting z=1 on just one selected interval and zero elsewhere. Thus parity alone cannot give this all-depth step for arbitrary cap-three inputs. The prime-dependent target is an invariant giving sparse marked certificates (hits or matched free-rank endpoints) on the candidate cones as depth grows. Compare the distinct [random-gap problem](https://people.maths.ox.ac.uk/~chase/gilbreath.pdf#page=1) and [Odlyzko's finite computation](https://doi.org/10.1090/S0025-5718-1993-1192979-9).

## Replay

The following checks compare the sweep to explicitly expanded submask intervals; in the last loop they compare the high bit to the original absolute differences, independently of that expansion.

```python
from itertools import product

def pref(s,x):
    if x<0: return 0
    if s==0: return 1
    b=s&-s
    q=x//b
    return int(q%2==0 and q&~(s//b)==0)

def sweep(a,z):
    n=len(z); s=n-a
    B={0,s+1}
    for i,t in enumerate(z):
        if t!=1:
            B.update((max(0,i-a+1),min(s+1,i+1)))
    B=sorted(B); out=set()
    for l,r in zip(B,B[1:]):
        if pref(s,l-1)==pref(s,r-1): continue
        I=range(l,l+a)
        if all(z[i]!=0 for i in I):
            out.symmetric_difference_update([tuple(i for i in I if z[i]==2)])
    return out

for s in range(1024):
    parity=0
    for x in range(s+33):
        parity ^= int(x&~s==0)
        assert pref(s,x)==parity
for n in range(1,10):
    for z in product(range(3), repeat=n):
        for a in range(1,n+1):
            s=n-a; direct=set()
            for j in range(s+1):
                I=range(j,j+a)
                if j&~s==0 and all(z[i]!=0 for i in I):
                    direct.symmetric_difference_update([tuple(i for i in I if z[i]==2)])
            assert direct==sweep(a,z)
for n in range(2,9):
    for x in product(range(4), repeat=n):
        p=[y%2 for y in x]; a=1; row=list(x)
        for t in range(n):
            if any(p): a=t+1
            p=[u^v for u,v in zip(p,p[1:])]
            if t: row=[abs(u-v) for u,v in zip(row,row[1:])]
        assert (() in sweep(a,[int(y in (0,3)) for y in x]))==(row[0]>=2)
```

Equivalent exhaustive JavaScript replay: 557,568 prefix comparisons, 250,959 restricted polynomials, 87,376 complete cones.
