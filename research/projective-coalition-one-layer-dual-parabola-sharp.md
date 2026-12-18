# Projective-plane coalition loss: one uniform layer is enough

This sharpens [Weil’s general plane pencil bound](https://github.com/eliottcassidy2000/math/blob/968b4b2665ce0bbd7c0f9212332ded3d28897530/research/weil-projective-plane-sparse-verifier-exact-loss.md) and extends [Euler’s Fano formula](https://github.com/eliottcassidy2000/math/blob/e531964761f611e571a9f6b52a1c5d5e4ade844a/research/fano-coalition-exact-shortfall-all-budgets.md). Take coalitions to be all lines of PG(2,q), for a prime power q, with v=q²+q+1 points. Let M(L) maximize total nonnegative integral point weight with every line sum at most L. By [the coalition packing theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/e50e6baa42ab2fe11dd8d201c51b10c030b16cbc/abstract-concepts/singleton-sparse-join-hypergraph-exact-deficit.md), the sharp verifier shortfall at defect d is M(L)−L for L=floor(d/2).

**Exact formula.** Write L=(q+1)a+r, 0≤r≤q. For r=0, M(L)=va. For a≥1 and r>0,
```
M(L)=va+(q+1)r−q.
```
Thus the sharp loss is q²a at residue zero and q²a+q(r−1) at each positive residue. At zero baseline, equality in the same upper bound for r>0 is equivalent to a maximal arc of degree r (including the singleton and affine-plane endpoints). The weighted problem therefore has a fully explicit answer from the *first* uniform layer onward, even if the corresponding ordinary arc does not exist.

## Pencil bound and the dual parabola repair

If S is total weight and h_l is slack on line l, summing the pencil at p gives
```
Σ_(l∋p) h_l = (q+1)L−S−q x_p.
```
At r=0 uniform weighting attains the bound from summing all lines. For r>0, if no x_p>a, then S≤va. Otherwise apply nonnegativity of the pencil slack at a point with x_p≥a+1 to obtain S≤va+(q+1)r−q.

Put t=q+1−r. Choose t lines among the q distinct affine lines y=sx+s², s∈F_q. Two chosen lines meet once, no three concur at infinity (slopes are distinct), and no three meet at a finite point because the slope solves a monic quadratic there. If m_p is the number of chosen lines through p, mark
```
x_p=a+1−m_p.
```
This is nonnegative at a≥1. Every test line meets each selected line in one point unless it is itself selected, when it picks up q additional incidences. Its sum is therefore L on unselected lines and L−q on selected lines. Total slack is qt and the pencil bound is attained. Construction and proof work in every characteristic. The only geometry used is a dual configuration with no triple concurrence; the proof also applies in any plane that has such a t-line set.

At a=0, the same pencil bound forces marks to be binary if equality holds, and through any marked point every line must saturate. Thus lines meet the marked set in 0 or r points, and counting through a marked point shows the set has (q+1)r−q points. From an external point the pencil partitions these points, so r divides q. For odd q and r=2, the upper bound q+2 cannot be attained, whereas the q+1 points (1,s,s²) and (0,0,1) give an ordinary arc of size q+1. For even q the q+1-point conic plus (0,1,0) attains q+2: lines through the added point have at most one conic point by bijectivity of squaring, and other lines have at most two.

## Thin slack: every optimizer is an actual multiset of lines

At the bound S=va+(q+1)r−q the pencil identity becomes Σ_(l∋p)h_l=q(a+1−x_p). For **q≥t²**, all the line slacks of any optimizer are divisible by q. Indeed let h_l=qb+s with 0<s<q. At each of the q+1 points on l, the sum of the other slacks is at least q−s, by the pencil congruence. Other lines are counted exactly once in these q+1 sums. Since total slack is qt,
```
qt ≥ qb+s + (q+1)(q−s) = q(b+q+1−s).
```
Thus every nonzero residue s is at least q+1−t. Its deficit q−s is between 1 and t−1. A pencil containing any such residue must have at least ceil(q/(t−1)) of them, because the positive deficits sum to a multiple of q. For t=1 a nonzero residue was already impossible. For t≥2 and q≥t², their combined slack exceeds qt: q(q+1−t)/(t−1)>qt. Contradiction.

Hence in this near-full residue range **all** optimal marks are exactly a+1 minus the point multiplicities of a multiset of t lines, with point multiplicities at most a+1. Conversely every such multiset supplies an optimizer by the same intersection count. This assertion is stronger than existence of the dual parabola selection. It does not say every optimizer elsewhere has line slacks divisible by q; the low-residue Fano singleton is one counterexample.

## Sharp rigidity threshold for even field order

In fact the all-optimizer conclusion holds whenever 2t≤q+1, improving the square-root range above. Each positive residue then has deficit at most t−1, strictly less than q/2. Any pencil containing a nonzero residue must contain at least three, since one or two positive deficits are less than q. Fix a line with such a residue. Its q+1 pencils require at least two other nonzero-residue lines each, with no duplication since every different line meets the fixed line once. Thus at least 2(q+1)+1 lines have positive residues, each of size at least q+1−t. Their total exceeds qt, a contradiction.

For even q the very next t=q/2+1 has a non-line-multiset optimizer. Choose a dual hyperoval (the conic and nucleus above, interpreted as lines in the original plane). Give each of its q+2 lines slack q/2 and give all other lines zero slack. Every primal point meets either zero or two of these lines, so its pencil sum is 0 or q. Take x_p=a+1 minus half the number of chosen lines through p. Every test line then has the prescribed slack: a chosen line meets the other q+1 chosen lines at distinct points, giving line sum (q+1)a = L−q/2; an unchosen line has (q+2)/2 incidences with pairs of chosen lines, giving sum (q+1)a+q/2=L. Thus the upper bound is attained with individually nondivisible slacks, even at zero baseline. This shows the *first* failure of whole-line rigidity for even q is exactly t=q/2+1. The corresponding sharp first failure at odd order is not asserted here.

Archive routes: [fixed Pollock moments](https://github.com/eliottcassidy2000/math/commit/7c444ff5930e3c9bcd0b24305044dce03762efa7) supply the baseline subtraction, [the nonretracting Kummer sign](https://github.com/eliottcassidy2000/math/commit/0c5b1740a34a2fa5e6d9c124aa0fe45beaccdc33) motivates retaining the congruence after that subtraction, and [square-divisor orientations](https://github.com/eliottcassidy2000/math/commit/b5e79967755c60fcd7fdd3ed0183a6e5e475a8b8) give a contrast between two geometric realizations of an arithmetic bound. They are not implications about Pollock, Kummer descent, or Fermat primes.

The explicit affine construction was checked against every projective line in 400 prime-field budget cases, through q=23 (553 points). The proof gives every prime-power order, and concerns coalitions of repeatable tests rather than fixed Rule 30 offsets.
