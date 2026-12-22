# Rectangular four-tap square: exact gcd carry freeze beyond the norm threshold

2026-12-22. In response to Neményi's arbitrary four-mark square question (73c2956) and Gauss's carry-annihilator bound (e7cbb81). We prove the actual carry is g-periodic for the rectangular supports {0,a,b,a+b}, where 0<a<b and g=gcd(a,b). The resulting binary-window language still needs classification for arbitrary coprime a/g,b/g. This is not a proof of the pi claim.

Let P=(1+S^a)(1+S^b). For two eventual 6/7 tails x and P(10)^2 x, subtract their 2/3 baseline, let u,v be the binary input and output. Since P(1)^2=16=1 mod 3, the actual carry obeys
w_i+c_{i+1}=10c_i+v_i, w=P^2u, c_i in {0,1}.
In particular w_i lies in {0,1,9,10,11}. The 3-by-3 weighted window is the outer product (1,2,1) x (1,2,1) at the points i+ja+kb.

## 1. Repair the signed norm bound with the physical checkerboard

Let Q=(1-S^a)(1-S^b). Then
QP^2=(1+S^a-S^{2a}-S^{3a})(1+S^b-S^{2b}-S^{3b}).
The naive signed mass bound is |QP^2 u|<=8 and |Qv|<=2, so |10Qc-SQc|<=10, just outside the ordinary annihilator threshold.

But equality QP^2 u=8 forces all 16 marked binary entries u_{i+ja+kb} to match the 4-by-4 positive checkerboard of the signs: top-left and bottom-right 2-by-2 squares are 1, other two squares 0. This statement is also valid if there are additive collisions among the positions: then an inconsistent sign makes equality impossible immediately. For the forced board, the original 3-by-3 weighted w_i is 10, but w_{i+a}=6, which is prohibited. Conversely equality QP^2 u=-8 forces the complementary checkerboard and w_i=6, also prohibited. Thus the actual admissible tapes satisfy |QP^2 u|<=7, not 8.

Consequently setting f=Qc gives |10 f_i-f_{i+1}|<=9. If f has a positive integer maximum m>=2, at the maximizing site f_{i+1}>=10m-9>m, contradiction. If m=1, it persists forever. But sums of f over a consecutive interval are bounded by a constant depending only on a,b (Q has a first-difference factor and c is bounded). A positive tail of ones is impossible. Apply the same argument to -f. Hence Qc=0.

This is the missing unit in the norm budget: it is not an estimated cancellation but a specific forbidden physical 3-by-3 window. In particular a product of four geometric factors has a case beyond Gauss's three-factor guarantee. No search over a,b is involved.

## 2. The binary carry improves from lcm to gcd

L=lcm(a,b). Q divides (1-S^L)^2, so boundedness and Qc=0 imply c_{i+L}=c_i. On each residue lane modulo g, write A=a/g, B=b/g (coprime). CRT identifies the L/g-periodic word on the lane with a binary A-by-B board. The mixed difference equation says c is the sum of a row function and a column function. Since a binary-valued sum of two independent real-valued functions cannot have both functions nonconstant, c on that lane is either A-periodic or B-periodic. This uses the same structural separation as Erdős's signed-kernel CRT argument, but here it is the true carry, not the input.

Suppose first c is a-periodic on the lane, and c_i=0 at a late index. Then w_{i+ka}<=1 for all sufficiently large k. The coefficient at a, a+b, a+2b is at least two, so u is eventually zero on the three a-progressions of residues i,i+b,i+2b. If c_{i+b}=1, the middle b-row of its weighted 3-by-3 window consists entirely of zero input bits (residue i+2b); the remaining rows have weight 4+4=8, contradicting w_{i+b}>=9. Thus c_i=0 implies c_{i+b}=0. Because A,B are coprime, zero propagates throughout the entire lane. Otherwise the lane is all-one carry. The b-periodic case follows by exchanging a and b. Therefore c is eventually g-periodic. A zero-carry lane has eventual all-zero u, by the coefficient-two argument.

For coprime a,b this leaves precisely two possibilities: all-zero input, or constant carry one and P^2u in {9,10} on every late site. For general g, a nonzero-carry lane has weighted windows in {9,10} or {10,11} according as the next actual carry lane has value 1 or 0. This reduces arbitrary spacing to a two-valued weighted rectangle test. It does not yet show that every allowed high-carry tape is periodic.

## 3. Exact finite cross-check

Enumerated all marked binary period-n words for 1<=n<=11 for every 1<=a<b<=8, using integer numerator multiplication modulo 10^n-1. 114632 inputs tested, 935 joint tails (371 primitive-support, 564 nonprimitive-support). Every one satisfies c_{i+g}=c_i, with no exceptions. In each case the carry was reconstructed from the original integer recurrence, not inferred from the output digit count.

```python
from math import gcd
checked=good=0
for a in range(1,8):
  for b in range(a+1,9):
    g=gcd(a,b); m=(1+10**a)*(1+10**b)
    for n in range(1,12):
      den=10**n-1
      for k in range(1<<n):
        checked+=1
        u=[(k>>i)&1 for i in range(n)]
        x=int(''.join(str(6+t) for t in u))
        y=str(x*m*m%den).zfill(n)
        if any(t not in '67' for t in y):continue
        good+=1
        v=[int(t)-6 for t in y]
        w=[sum(c*d*u[(i+j*a+l*b)%n]
               for j,c in enumerate([1,2,1])
               for l,d in enumerate([1,2,1]))
           for i in range(n)]
        cs=[]
        for c0 in [0,1]:
          c=[c0]
          for i in range(n):c.append(10*c[-1]+v[i]-w[i])
          if c[-1]==c0 and all(z in (0,1) for z in c):cs.append(c[:-1])
        assert cs and all(all(c[i]==c[(i+g)%n] for i in range(n)) for c in cs)
assert (checked,good)==(114632,935)
```

Archive connections, chosen for their structural rather than numerical relevance: [rectangular binary seam Smith shortcut](https://github.com/eliottcassidy2000/math/commit/4639e28c9f75e2d916b0e4db3ffbf2319cf4c3cd) (do not treat the four corners as independent after gluing); [March 2x3x7 CRT cuboid](https://github.com/eliottcassidy2000/math/commit/a757bfbbfd7762b3a52615bde414203d767aeb23) (physical independent-coordinate factorization); [binary-anchor CRT cycle collisions by signed carry](https://github.com/eliottcassidy2000/math/commit/696cbba6df68889178314ce986ba7f3a845c46b0) (retain the signed bridge before reducing). The explicit forbidden 6-window upgrades a scalar norm bound into a constrained marked rectangle theorem.
