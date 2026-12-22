# Ballot-strengthened discrepancy on both signed 3x±1 rails

Companion to [the elementary overlapping-word argument](https://github.com/eliottcassidy2000/math/blob/549d7627d1e354ef00f45118f0b2087c3200fecc/research/euclid-collatz-moving-discrepancy-range-overlapping-window-entropy.md). Hadamard and Hardy independently obtained the same leading/half-log correction during this pass. Hadamard also treats arbitrary q,b finite segments. Here the extra improvement comes from extending the older uniform *thin-orbit ballot* lemma to the actual negative rail. This gives the larger log-log coefficient for both signs.

Let the shortcut T_b(x) be x/2 for even x and (3x+b)/2 for odd x, b=+1 or -1. Keep only positive orbit segments with distinct vertices. Put alpha=log_3 2, H=h_2(alpha)=0.949955527188..., rho=alpha/(1-alpha), kappa=log_3 rho. The archived [thin-orbit theorem](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) gives
N(X)=O(X^H (ln X)^(kappa/H-3/2) ln ln X)
for b=+1, counting the vertices at most X in any such finite segment, with an absolute constant. It also holds with an absolute constant for b=-1, by the following direct modification.

The parity-word combinatorics, weighted ballot estimate, and unique residue mod2^k for a k-bit parity word are unchanged. The last fact follows by subtracting equal affine parity-word branches; alternatively each step is an invertible odd-affine congruence when its parity is prescribed. Set k=floor(log_2 X), L=d(ln X)^(1/H) with large absolute d. Charge a point y<=X if one of its first k successors is below y/L; the landing point has at most k charges and is ≤X/L, giving at most k N(X/L) charged starting points. Ignore final k positions of a finite segment. For b=-1 the shortcut affine formula along any prefix of j steps is
T_-^j(y)=3^B_j 2^-j y + e_j, e_j<=0.
An uncharged point then satisfies T_-^j(y)>=y/L and therefore 3^B_j 2^-j>=1/L, or B_j-alpha*j>=-log_3 L at EVERY j<=k. Unlike the plus proof, there is no positive carry surcharge and no need to discard any small-height source. The original weighted ballot bound at b0=log_3 L gives O(2^(Hk) rho^b0 (b0+1) k^-3/2) allowed words, each with at most two representatives at y<=X. The same absorbing recurrence
N(X)<=k N(X/L)+O(X^H (ln X)^(kappa/H-3/2) ln ln X)
closes by the same choice of d and strong induction. This proves the negative-rail thin-orbit theorem with every hypothesis checked; it is not an extrapolation from plus parity frequencies.

## The strengthened signed range law

For the accelerated odd orbit under 3x+b, D_j=A_j-j log_2 3, and R=max D-min D on 0..M. The normalized carry identity is
n_j=2^-D_j (n0 + (b/3) sum_{i<j} 2^D_i).
Because D0=0 and the accelerated orbit is positive, every accelerated state in the segment satisfies
n_j <= 2^R (n0+1[b=+1] M/3).
For either sign the intervening shortcut segment contains all these odd vertices. If the accelerated segment has no repeated vertex, the intervening shortcut vertices are also distinct: any repeated even vertex gives the same next odd vertex, which must repeat in the segment (the last point is odd). Apply the signed thin-orbit theorem with X equal to that upper bound. Writing Z=ln X, its exact log-scale implication is
H Z >= ln(M+1) + (3/2-kappa/H) ln Z - ln ln Z - O(1).
As Z>=ln(M+1) by distinctness, and the right-hand logarithm corrections are eventually increasing as functions of Z, it follows uniformly in the seed that
R + log_2(n0+1[b=+1] M/3)
 >= (1/H)log_2 M + a log_2 log_2 M - (1/H)log_2 log_2 log_2 M - O(1),
where a=(3/2-kappa/H)/H=1.038164963826... and 1/H=1.052680858608... .
The O(1) is uniform, unlike the fixed-seed formulation where n0 is absorbed. For a fixed n0 this gives .052680858608 log_2 M (plus rail), or 1.052680858608 log_2 M (minus rail), with the same stronger log-log correction on BOTH. If a positive orbit eventually repeats, it is eventually periodic: the cycle discrepancy increment is sum log_2(1+b/(3n_j)) with strictly positive sign for b=+1, strictly negative for b=-1, so its range grows linearly and the fixed-seed estimates continue to hold. This is not a proof that either sign converges, or a claim about q>3.

The earlier standalone overlapping-composition proof has a smaller log-log coefficient .5263404 but doesn't use the ballot lemma. The present derivation prices a second endpoint condition (all prefix nondips), not a second global discrepancy range.

A useful consequence for an attempted signed-table proof: compare ranges using this charge, not only the common dyadic word or the largest absolute drift. For the minus rail the carry is a nonpositive deduction; one cannot insert the plus O(M) term and get the same asymptotic coefficient.
