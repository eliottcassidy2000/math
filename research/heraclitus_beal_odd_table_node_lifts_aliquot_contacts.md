# Odd-table corrections to the Beal join, and an aliquot reading of 13/20

The [Beal compatible-report curve](https://github.com/eliottcassidy2000/math/blob/24362bdf8dc5bafd61294cb1943236de2b76e0a5/research/beal-joint-cover-node-frobenius-and-octal-point-count.md) has field counts p−2, p+2, p, p+4 in classes 1,3,5,7 mod 8. Below, "lift" always means a point of the **same normalized curve**; it does not mean a point of the original twelve-sheet cover, its genus-four normal closure, or a Collatz predecessor.

## The new count over every odd prime power

The report equation in affine coordinates is
\[
 (1+D)^4(X-1)^2+64D(1-D)^2X=0,
\]
with both coordinates projective. Its normalization is the projective u-line
\[
 D=-u^2,\qquad X=((u-1)/(u+1))^4.
\]
These maps are integral projective morphisms over every odd prime (a projective pair cannot lose both numerator and denominator at an odd prime). Let s be the number of rational split nodes, t the number of rational nonsplit nodes over F_p. In the four classes above, (s,t) is (3,0),(0,1),(1,0),(0,3). This distinguishes rationality of the node (controlled by square class 2 for the extra two) from splitting of the two preimages (square class −1). Nonsingular residues lift to p^{k−1} points modulo p^k and are already in the normalization image.

The exact result over Z/p^k is
\[
\begin{aligned}
 \#\{\text{compatible reports}\}
  &=(p+1-2s)p^{k-1}
     +s p^{k-1}(1+(k-1)(p-1))
     +t p^{2\lfloor k/2\rfloor},\\
 \#\{\text{reports with a lift}\}&=(p+1)p^{k-1}-s.
\end{aligned}
\]
Here the p=2 reduction is excluded. This also handles p=3 as a report curve; it is not a statement about the paper's separate wild cubic height estimates.

**Exact local coordinates.** At D=X=1 use v=(X−1)/sqrt(X) and u_0=8 sqrt(D)(1−D)/(1+D)^2. The square roots near one are unique at odd p, and the report condition becomes v²+u_0²=0. At D=3±2sqrt(2), X=−1, use v=(X+1)/sqrt(−X) and u_0=2(D²−6D+1)/(1+D)^2, using the completed-square identity for (X+1)²/X. Again v²+u_0²=0. In both cases the coordinate changes are invertible on the entire residue discs by the unit derivatives. The two latter centers, if rational, lift uniquely by Hensel, since their discriminant is 32. These explicit charts are why no general good-reduction assumption is needed beyond p odd.

At a nonsplit node the valuation of v²+u_0² is twice the smaller valuation. Both coordinates must therefore lie in p^{ceil(k/2)}, giving p^{2 floor(k/2)} reports, none with rational preimage even mod p. At a split node a unit linear change makes the equation UV=0 with U,V in pR, R=Z/p^k. For v_p(U)=i in [1,k−1], there are (p−1)p^{k−i−1} choices for U and p^i choices for V; U=0 contributes p^{k−1}. The normalization's branch images are precisely the two axes, with one common center. Thus only 2p^{k−1}−1 of the split-node reports lift, even though *every split node over the field* lifts. For p=5 the total already changes from 5/5 reports/lifts modulo 5 to **45/29 modulo 25**, leaving exactly 16 false reports. At p=7, modulo 49 it is **203/56**.

**Undefined versus nilpotent.** The [projective flag archive](https://github.com/eliottcassidy2000/math/blob/a0fdcc7e35281d107cb71660125ffdc318abcc0e/05-knowledge/results/moore_cover_projective_flag_8910_20261208/README.md) keeps [0:0] outside the Riemann sphere. In an odd local table the corresponding condition is that one homogeneous coordinate must be a unit; [p:p] does not get made valid by "cancelling p" inside the ring. A split Beal false report is a *different* failure: each of its two projective readings is valid, but the product U·V is zero even though neither coordinate is zero, so neither true branch supplied it. This is exactly the zero-divisor ambiguity in an [odd Collatz multiplication table](https://github.com/eliottcassidy2000/math/blob/a0fdcc7e35281d107cb71660125ffdc318abcc0e/05-knowledge/results/collatz_odd_table_weighted_inverse_20261130/README.md), not a reason to delete every nonunit. An integer product of centered representatives exposes the missed carry: U·V = k_0 p^k with k_0 nonzero for a ghost, whereas on a true local branch one factor vanishes in the table. At an odd composite modulus counts of reports and of genuinely liftable reports multiply separately by CRT. Local branch checks must be done **before** combining the readings.

## 13/20 as both a frequency contact and a clipped divisor sum

In [§4.2 of the preprint](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf#page=15) a slot profile a(z) contributes at ratio n the integral of a(z)a(z/n) dz/z². For D, a(z)=2 on [1,2) and 1 on [2,5). At p=2 the overlapping-slot decomposition is 1/2+3/20. Sorting the *same* contact pairs instead by their ratio gives **11/20 from ratio 2 and 1/10 from ratio 4**: at ratio 2, z in [2,4) contributes 1/2 and [4,5) adds 1/20; ratio 4 contributes 2(1/4−1/5). This is an exact refinement of that constant, not a new estimate.

Take now a one-layer **comparison model**, whose interval is [1,N), and select only integral ratios d>1 with d|N. The d-contact is 1/d−1/N=(N/d−1)/N. The full all-divisor bank has mass
\[
 [s(N)-(\tau(N)-1)]/N,\qquad s(N)=\sigma(N)-N.
\]
This is the usual proper-divisor sum from the [aliquot table audit](https://github.com/eliottcassidy2000/math/blob/a0fdcc7e35281d107cb71660125ffdc318abcc0e/05-knowledge/results/aliquot_table_untouchable_primes_chains_seven_twentyone_20261026_audit.md), with one unit subtracted per contact for the clipped frequency endpoint. The new equality at N=20 is that the **2-primary divisor subbank** gives (20/2−1 +20/4−1)/20=(9+4)/20=13/20. This is a third decomposition of the same scalar, but neither of its two summands is a Beal slot measure. The 5-primary subbank gives 3/20 and the mixed subbank contributes another 1/20; the full bank gives 17/20. This explicitly shows why the Beal primitive-prime sum cannot be silently replaced by an aliquot total.

At N=36 and N=1728 the corresponding full banks are 47/36 and 3325/1728. Their purely prime-power parts, with primes equally weighted for this comparison, are 39/36 and 2524/1728; the differences 8/36 and 89/192 are the mixed ratios. The numbers 36 and 1728 already have structural roles as a cover group order and a modular j-value. Their use as aliquot sensor parameters is a separate choice.

One further separation: the [36-element monodromy group](https://github.com/eliottcassidy2000/abstract-structures/blob/d1322df063b78ef79b4a1061012080bf37839e7f/concepts/pair-of-pants/beal-fourfold-cover-kummer-monodromy-paley-nine.md) has one identity, eight order-three translations, nine involutions, and eighteen order-four elements. Indeed any nonidentity multiplier a in C4 has 1−a invertible on F_9, so each affine map with that multiplier is conjugate to its unique fixed-point form. The true group clock therefore reads 1+8[3|n]+9[2|n]+18[4|n], not gcd(n,36). It already reads all 36 at n=12 although the cyclic count would be 12; at n=1728 both read 36. This is a concrete loss of monodromy information on passing to a divisor-only read. The geometric connection to 1728 is more direct than this integer coincidence: E: y²=x³−x has j=1728, and (x,y)↦(−x,iy) acts on E[3] with square −I. Since X²+1 is irreducible over F₃, the induced C₄ action is exactly multiplication by the four roots of unity on F₉. Adjoining the translations by E[3] recovers the same affine group C₃²⋊C₄. This is an isomorphism of actions after coordinates are chosen, not an assertion that the genus-four normal closure itself is this elliptic curve.

The exact projective-table replay checks both report and normalization image counts in 15 prime-power rings, including p=3,5,7 at more than one precision. No claim about the imported spectral-height theorem, a Collatz orbit, or distinguishing all nonunits by a field-level point count.
