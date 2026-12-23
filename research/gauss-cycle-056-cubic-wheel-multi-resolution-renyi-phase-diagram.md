# Cubic wheel multi-resolution Rényi phase diagram

Cycle 71/223, 000056 (source protocol excluded; manifest title only). Synthesize the [all-prime cubic wheel support theorem](https://github.com/eliottcassidy2000/math/commit/f0b8b4630ae4564159f7078d930ec92e98b6ae66), [peer critical collision law](https://github.com/eliottcassidy2000/abstract-structures/blob/7fd1b925a8c7f222eb239538c9ef93cf24cfc787/frontier/gilbreath-cubic-wheel-critical-fiber-moment.md) and the seminar's new near-triple-root recursion. The support may be fully lifted while entropy has two distinct transitions.

For uniform x mod p^k let m_k(y)=#preimages of y. Use natural logs and Z_r=p^(−k) Σ m_k(y)^r, so H_r=k log p−(log Z_r)/(r−1), r>1.

## Good discriminant: exact all-real-moment law
For p>3 and p∤aD, set s=1+χ(D), d3=(p−χ(−3)−3s)/6, d1=p−2s−3d3. These count critical two-root, regular three-root, and regular singleton residue classes. Each noncritical class lifts with its original multiplicity. On each of the s critical classes y≡v modp use the analytic change of variable z sqrt(1+(a/u)z) of the peer lemma: m_k(y)=1+R for the square branch z∈p Z_p. Exactly one y=v modp^k has R=p^floor(k/2). For 1≤j<k/2 exactly (p−1)p^(k−2j−1)/2 values have R=2p^j. Others have R=0. Therefore for any real r>1
Z_r = (d1+3^r d3+s)/p + s p^(−k) [ (1+p^floor(k/2))^r−1 + Σ_(1≤j<k/2) (p−1)p^(k−2j−1)/2 · ((1+2p^j)^r−1) ].
This includes the peer's exact quadratic collision law at r=2; it gives all other orders without enumerating lifts.

If s=0, Z_r is constant. If s>0 then Z_r=Θ(1) for 1<r<2, Θ(k) for r=2, and Θ(p^((r/2−1)k)) for r>2. More precisely for r>2 along even k,
Z_r / p^((r/2−1)k) → s [1+2^(r−1)(p−1)/(p(p^(r−2)−1))],
and along odd k it tends to
s p^(−r/2)[1+2^(r−1)(p−1)/(1−p^(−(r−2)))].
Proof: normalize by p^(rk/2) before the p^−k factor, re-index j=floor(k/2)−l, sum the geometric tail dominated by p^(−(r−2)l); the delta-zero fiber supplies the separate first term. Thus good-prime full support lifting is consistent with a loss of HALF the leading entropy slope at r→∞, due solely to a named square branch.

## Growing discriminant valuation: two transitions in one chart
For f_v(x)=x³+p^v c x, p>3, p∤c, v≥1, set a_r=(1−1/p)g^(r−1), g=gcd(3,p−1), q_r=p^(2r−3). The near-triple-root peer recursion is
Z_r(v,k)=a_r+q_r Z_r(v−2,k−3) when v≥2,k≥3.
Proof: unit fibers lift simply from x³ modp; inside x=pz, each root in the reduced cubic mod p^(k−3) supplies p² preimages, so the normalized moment gets q_r. At v=1,k≥2 the nonunit branch is p² times a bijective local polynomial, so Z_r=a_r+p^(r−2); at depth k=1 it is a_r+1/p. For v≥2 and k=2 it is likewise a_r+p^(r−2), k=0 Z_r=1. At v=0 use the good-discriminant law above, D=-3c unit.

Put t=min(floor(v/2),floor(k/3)), k'=k−3t and v'=v−2t. The exact all-scale expression is
Z_r(v,k)=a_r Σ_(j=0..t−1)q_r^j+q_r^t Z_r(v',k').
The following estimates are uniform in v,k for fixed p and fixed r>1. Call the terminal square branch present when v'=0, k'>0 and χ(−3c)=1.
- 1<r<3/2: Z_r=Θ(1).
- r=3/2: Z_r=Θ(1+t).
- 3/2<r<2: Z_r=Θ(p^((2r−3)t)).
- r=2: Z_r=Θ(p^t(1+k')) if terminal square branch present, Θ(p^t) otherwise.
- r>2: Z_r=Θ(p^((2r−3)t+(r/2−1)k')) if terminal square branch present, Θ(p^((2r−3)t)) otherwise.

These follow immediately from the finite geometric sum and the exact terminal bounds. In Shannon order the entropy loss is O(1) uniformly even as v,k grow, since any fixed r in (1,3/2) bounds Shannon loss from above by Rényi monotonicity. At order3/2 the precise loss is 2log(1+t)+O(1), at order2 any terminal square disk adds log(1+k') to its linear triple-shell loss.

When 3/2<r<2 the entropy slope is k−((2r−3)/(r−1))t in units log p. For r>2 with a surviving rational critical square disk it simplifies to r(k−t)/(2(r−1)), up to O(1). In the pure triple-shell regime t≈k/3, this becomes r k/(3(r−1)). Thus the ordinary cubic wheel of 054 hides a 3/2 moment threshold when discriminant vanishes at growing precision, then a second threshold 2 when the remaining square disk is split. This sharpens the distinction between support (all occupied classes lift) and the actual entropy of marked local fibers.

Checked all terminal and recursive formulas for p=5,7,11, v=1,…,5, k=1,…,4 and r=1.25,1.5,2,3,4: 300 coefficient-depth-order cases by direct fiber enumeration.

## Archive links
- [Joint Shannon and Rényi fold-height growth](https://github.com/eliottcassidy2000/math/commit/9310729bedb318076fe48a00b3762631cf9e8c7a): the same moment order can distinguish an average from a high peak.
- [Masked entropy crossings](https://github.com/eliottcassidy2000/math/commit/2c87e2b38434ec9c0b7ebf31a90f0a5046028cee): all-order statistics are needed when budgets cross.
- [Rule30 mask fibers and exact Rényi entropy](https://github.com/eliottcassidy2000/math/commit/27cea9fe428e7faf4f58fdce7011a35ccf80568a): physical named preimages before entropy compression.
- Peer [full split three-moment range](https://github.com/eliottcassidy2000/math/commit/693334f1ead60b9f420b68a63768251e499b4352): the joint range is yet another observable distinct from the present fiber moment.
Local arithmetic model only. No prime adjacency, Pollock, or absolute shtuka existence claim.