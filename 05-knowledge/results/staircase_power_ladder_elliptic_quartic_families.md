# The staircase power ladder: kept marks, cubic families, and an elliptic quartic continuation

The [earlier triangular balance towers](../../07-reflections/triangular-power-balance-towers-and-additive-square-bridges.md) and [Pell / parity chord construction](consecutive_power_pivots_pell_matchings_and_parity_chords_20261209.md) give the two equal-step rungs. The [uniform higher-degree obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/57e4b08faa2a188029fc05ed119b24fbd9caa5e0) shows the growing d-versus-(d−1) equal-step pattern really stops after squares. The progression is not lost: after retaining the mirror marks but changing the spacings, there are explicit infinite **primitive, all-distinct positive** cubic and quartic families. In particular the small quartic example just reported extends into an infinite elliptic family.

## Two legs and two hypotenuse levels agree at every transverse address

Let Δ_n={(i,j)∈Z²:i,j≥0, i+j≤n−1}. Moving both legs one step outward gives L_n with i,j≥−1 and i+j≤n−1. Keeping the legs in place and moving the hypotenuse two levels gives Δ_(n+2). Translation by (1,1) identifies the enlarged shapes. There is a more localized bijection that leaves the old staircase fixed: for each transverse label d=i−j with |d|≤n+1, the L-shaped added cells have exactly one new cell, at min(i,j)=−1. The two hypotenuse layers have exactly one new cell at min(i,j)=floor((n+1−|d|)/2). Match those cells and fix Δ_n pointwise. This preserves d and commutes with transpose, but does not preserve the radial coordinate v=i+j. The two boundaries therefore add 2n+3 cells, precisely one fixed center and n+1 transpose pairs. This is the exact +2 geometry underlying the two parity towers of the marked spine; it does not identify independently relabeled tournament counts.

In coordinates d=i−j, v=i+j the lattice condition is d≡v mod 2, and v²+d²=2(i²+j²). Thus this particular leg-to-boundary bijection preserves every signed transverse statistic and the radial parity but not the radial moments. For a Laurent generating function keeping both labels, its difference is divisible by T²−1 in the radial marker T. The earlier staircase modes distinguished changing one endpoint from changing both; this is a coordinate-level transport between the two literal boundaries.

## Why the consecutive pivots are exactly linear and square on the growing ladder

The reflected list x−j h, x+j h for 1≤j≤m leaves x as the unmatched term. When comparing degree d powers, all even offsets cancel within the pairs. With u=x/h the required equation is
    u^d = 2 Σ_(l odd≤d) binom(d,l) (Σ_(j=1)^m j^l) u^(d−l).
The first surviving moment gives the exact centers m(m+1) and 2m(m+1) at degrees one and two. At higher degree the cubic and later odd moments are actual extra data, not a shifted copy of the first moment. The linked uniform bound excludes rational u for d≥3, d²≤5m(m+1), covering the growing ladder m=d−1. A rational stride does not help: the pivot equation is monic in the normalized coordinate. The next two constructions deliberately keep the mirror operations but abandon equal spacing.

## Cubes: a simple primitive family with five distinct bases

For any x,y,z,
    (x+y)^3+(x−y)^3 − (x+z)^3−(x−z)^3 = 6x(y²−z²).
Fix y=14, z=13, x=36t³, t a positive integer. Since y²−z²=27, the right side is (18t)³. Hence
    (36t³+13)^3+(36t³−13)^3+(18t)^3
      = (36t³+14)^3+(36t³−14)^3.
All five bases are positive and distinct: at t=1 the small base 18 is already less than 36−14, and that inequality only grows. The gcd is one since two bases differ by one. The family is not a common scaling; the ratio of the two terms differing by one varies with t. This goes beyond supplying one bounded witness.

## Fourth powers: the exact size-12 witness lies on a positive-rank curve

Use the reported identity
    2^4+3^4+5^4+12^4 = 4^4+9^4+11^4.
The paired entries (3,12) and (4,11) have the same center 15/2. The remaining changing endpoints 5 and 9 have center 7 and gap 2, while the 2 is a fixed mark. Let those two centers move independently, calling them x and t. The mirror formulas are
    (x+y)^4+(x−y)^4−(x+z)^4−(x−z)^4
      =12(y²−z²)x²+2(y⁴−z⁴),
    (t+2)^4−(t−2)^4=16t³+64t.
Put y=9/2 and z=7/2. Then the exact same seven-term pattern balances if and only if 12x²=2t³+8t−67:
    (x+9/2)^4+(x−9/2)^4+(t−2)^4+2^4
      = (x+7/2)^4+(x−7/2)^4+(t+2)^4.
Under X=6t, Y=36x the parameter curve is
    E: Y²=X³+144X−7236.
The size-12 witness is P=(42,270). This point has infinite order. For example, by [Lutz's integral torsion theorem](https://doi.org/10.1515/crll.1937.177.238), its nonzero Y² would have to divide 4·144³+27·7236² if it were torsion. But 5|270 and the latter integer is 3 modulo 5. Equivalently the doubling slope at P has denominator divisible by 5 in lowest terms and the doubled point cannot be integral.

An infinite subgroup of the compact real elliptic curve has nontrivial elements tending to the identity (take differences of nearby multiples). Their X-coordinates tend to positive infinity, since the real cubic has positive leading coefficient. Replace Y by |Y| and use t=X/6, x=|Y|/36. Then x grows asymptotically as t^(3/2)/sqrt(6), so eventually all seven bases are positive and distinct: the x-centered four lie above the t-centered two, both above the fixed 2. Clear denominators, then divide the common gcd. The resulting primitive identities are infinite up to scaling because the ratio (t+2)/2 is unbounded. This is an actual infinite family through the valid smallest example, not a rational approximation or the scaling of that one example.

For general degree d the difference of two even mirror pairs has degree d−2 in x, while the difference of two odd mirror endpoints has degree d−1 in t. This gives a systematic next search space: degrees three and four yield a linear/cubic and a quadratic/cubic correction respectively. At degree five the same construction does not automatically give an elliptic curve or an infinite progression; the isolated quintic witness alone cannot close that case.


## A fifth rung in the literature: an explicit primitive normalization

The preceding elliptic shift does not itself handle degree five. But the fifth rung also has an infinite rational family, by a different shift that cancels the two lowest moments. This is an explicit positive/primitive normalization of [the published 5-vs-4 substitution, §4](https://docs.vijnanaparishadofindia.org/jnanabha/jnanabha_volume_53_v1_2023/jnanabha_volume_53_v1_2023.pdf#page=132), not a claim that the underlying identity is new.

Choose coprime positive integers a,b with 1<a/b<2, and put D=a²−b². Take the fifth powers of the five bases
    D,  2D,  2a²+b²,  3a²,  (2b−a)(2a+b),
and on the other side the four bases
    3D,  3b²,  a²+2b²,  (2a−b)(a+2b).
Their sums agree. To see the underlying cancellation, set h=1, c=1, e=a/b, d=e²/c, b_*=c−d, and x=3/[2(e²−1)]. The shift comparison in the source, in this notation, is
    h^5+(b_*x)^5+(cx+h)^5+(dx)^5+(ex−h)^5
      =(b_*x+h)^5+(cx)^5+(dx−h)^5+(ex+h)^5.
It can be verified by expanding: the x⁵ terms cancel from matching bases; the x and x² coefficients are killed by b_*=c−d and cd=e². The remaining cubic and quartic coefficients yield the displayed x. Since b_*x=−3/2, moving the two negative fifth powers to the opposite sides contributes the positive bases h/2 and 3h/2. Clearing the denominator 2D yields the polynomial lists. Equivalently direct fifth-power expansion of the two lists verifies the identity over Z[a,b].

All bases are positive on the stated interval, including the two factorized ones. At (a,b)=(4,3) the lists are (7,14,41,48,22) and (21,27,34,50), all distinct. Distinctness and their relative order therefore persist on a nonempty open ratio interval around 4/3. The common gcd divides gcd(D,3b²), hence divides 3 by coprimality. Dividing by the gcd gives primitive identities. There are infinitely many reduced fractions in that interval, and the marked ratio 3b²/(3D) is strictly monotone there; the order of the labels persists, so these are infinitely many different solutions even up to scaling and permutation. The ladder of infinite primitive families is thus confirmed through degree five, by at least three distinct mechanisms, without inferring infinitude from the later finite sixth-to-eighth witnesses.
