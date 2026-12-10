# Maximum cycle splitting with minimum swap work at all depths

This extends Euler's rational-rounding minimum-work formula to every shallow wrap. The physical routing is the balanced two-color construction in the [shallow cycle spectrum](https://github.com/eliottcassidy2000/math/tree/5085003e34eddbb950a31791e19b51f7ebd28bf5/05-knowledge/results/hamilton_domino_shallow_wrap_lattice_sail_20261210).

There are q circular sites, B layers of adjacent matchings, and a final wrap R_r with 1≤B<r≤q/2. A cycle has winding/length vector (w,l) in the cone (r−B)l≤qw≤(r+B)l. The maximum number of cycles is selected by the lattice sail: write (r,q)=ka+nb with two consecutive integer points a,b on a visible edge bracketing the target ray, and maximum C=k+n. If the target ray meets a sail lattice point, no swaps are needed: the unmodified wrap already attains the maximum. Otherwise k,n>0 and order a,b so the function d(w,l)=qw−rl satisfies d(a)=−A<0<d(b)=D. Then kA=nD.

**The least total number of swaps among *all* maximum-cycle schedules is nD=kA. The cycle type multiset at minimum work is forced: k copies of a and n copies of b.** Both the depth B and this least work are achieved at once. No rationality or asymptotic hypothesis is used.

For every extremizer there is also an explicit excess penalty. Its cycle vectors each lie on the same supporting line because each contributed at least one unit to the count certificate and the bound is saturated. Since a,b are consecutive lattice points on that line, each such vector is a+j(b−a), j integer, and the collection of indices satisfies sum j=n. Its realized swap count is at least
\[
nD+D\sum(-j)_+ + A\sum(j-1)_+ .
\]
This bound is valid for every physical schedule of maximum cycle count, not just two-color ones.

## Proof

For any chosen subset of final cycles, track the lifted prewrap displacement of their participating tokens. A swap transfers at most one unit of displacement into the subset: when both participating tokens are inside the chosen subset, the transfers cancel. Choose all cycles with positive net prewrap displacement. This gives the lower bound sum (d(w,l))_+.

On the supporting line d at coordinate j is −A+(A+D)j. Because j is integral, the positive part admits the exact formula
\[
(-A+(A+D)j)_+ = Dj + D(-j)_+ + A(j-1)_+ .
\]
Sum over cycles to obtain the displayed penalty. If any j is outside {0,1}, the excess is strictly positive. Otherwise the types are forced by the sum and the number of cycles. The balanced routing uses only swaps between the faster and slower lanes, always advancing a fast token; therefore its work equals the total fast displacement nD. This proves attainability and uniqueness of the profile (not of the schedule).

If the target ray meets a sail lattice point, it is the primitive vector of the ray, i.e. (r,q)/gcd(r,q). The cycle count of rotation alone is gcd(r,q), so zero work is optimal.

## A small nontrivial demonstration of the penalty

At q=11,r=5,B=1, types a=(1,2), b=(2,5) may be ordered with b slower and a faster. Three fast cycles and one slow cycle cost exactly three swaps. A boundary point beyond the slow or fast neighbor, if present on a different board, adds an explicit cost per unit excursion along the integer edge. This is not a smooth convexity estimate: the secant bound is applied only at integer indices, where it is strict away from the two adjacent sites.

The same proof can be read as a two-stage linear certificate: the supporting functional first restricts all maximum schedules to a one-dimensional lattice; then the positive-part cost selects precisely the adjacent mixture. This is why the result does not require a search over all maximum-cycle schedules.


## The deep regime, including signed windings

For B≥r>0 the [deep construction](https://github.com/eliottcassidy2000/math/tree/7d525edff0a8396436b8ad01692a6a8c06f2997c/05-knowledge/results/hamilton_domino_arbitrary_wrap_balanced_split_spectrum_20261210) gives the maximum q−r(L−1), where L=ceil(q/(r+B)). It is useful to keep the supporting functional even when the cone permits negative w.

If L≥2, the integer functional l−(L−1)w is at least 1 on every cycle. For w>0, use l≥ceil(qw/(r+B))>(L−1)w. For w=0 this is l≥1; for w<0 it is strictly greater than 1. Thus every maximal schedule has w≥0 and l=1+(L−1)w for each cycle. The same two adjacent types, now a=(0,1), b=(1,L), bracket the target. Their net displacements are −r and q−rL>0. Indeed q/r≥2, and when L≥2 we have ceil(q/(2r))≤q/r with strict inequality for q/r>2; q/r=2 would force L=1. The positive-part penalty now gives the exact minimum r(q−rL), with unique minimum-work winding/length multiset. The earlier deep construction already uses exactly that many swaps.

If L=1 the output at maximum must be the identity and every cycle is a singleton. For a positive-winding singleton, d=q w−r≥(q−r)w. Positive windings sum to at least r even if the schedule permits negative windings, so at least r(q−r) swaps are necessary. The same deep construction attains this. Equality forces every positive singleton to have winding one and all others zero. Therefore the all-depth work optimum follows from the same signed-displacement budget, including arbitrarily long schedules.
