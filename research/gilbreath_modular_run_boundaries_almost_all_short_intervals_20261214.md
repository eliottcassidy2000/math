# Gilbreath: actual-prime modular double boundaries at exponent 14/15

2026-12-14. This sharpens [Gauss's shallow parity count](https://github.com/eliottcassidy2000/math/blob/bb601ce76a859e6314b80e9f46cd001987c71669/research/gilbreath_actual_shallow_rows_bicolor_lower_bound_from_prime_clusters.md) in a shorter depth range. Both changes matter: we count marked entry/exit pairs modulo any fixed modulus, and the prime-value exponent goes from 5/12 to 14/15. The proof uses almost-all short intervals rather than a worst-case prime gap. It does not prove a wall bound.

## Theorem

Let p_i be the odd primes, g_i=(p_(i+1)-p_i)/2, and D the adjacent absolute-difference operator. Fix an integer m>=2, a reduced class a modulo q=2m, and 0<epsilon<1/10. For all sufficiently large X, put R=floor(c log log log X), for a sufficiently small absolute c>0. There are at least X^(14/15-epsilon) distinct maximal runs p_i,...,p_j of consecutive primes congruent to a mod q, each of length at least R+1, with p_(i-1) and p_(j+1) in [X/2,3X]. Simultaneously for every 0<=r<=R, each such run supplies

- a left boundary cell D^r g_(i-1) not divisible by m;
- a right boundary cell D^r g_(j-r) not divisible by m;
- every depth-r cell using only internal gaps of that run divisible by m.

Distinct runs give distinct positions on each selected boundary at any fixed depth. The right boundary cells alone rule out an all-{0,d} row over this full value window whenever m divides d. In particular this works for odd d>1 by taking a fixed prime divisor, but is not uniform in d. At m=2 the result gives at least the stated number of odd and also even cells at each depth r<=R-1, using one internal cone per run for the evens.

## Exact modular wedge

If all inputs in a cone are 0 modulo m, the apex is 0 modulo m. With all but the leftmost (or rightmost) input 0 modulo m, the apex is congruent to plus or minus the exceptional input. Induction: the exceptional input touches exactly one cell in the next row, and the sign introduced by the absolute value changes no divisibility test. Inside the run g_i,...,g_(j-1) are multiples of m; immediately outside g_(i-1) and g_j are not, by maximality. Thus the modular statements are exact, even when the integer heights inside are large. Right and left boundary labels are intentionally kept separately.

## Counting short maximal runs, not starts in a run

Apply [Maynard, Dense clusters of primes in subsets, Theorem 3.3 and the proof of (6.26)](https://arxiv.org/pdf/1405.2593#page=11) at q fixed, using its localized count before passage to the initial segment, as in Gauss's note. It gives at least c_q X/(log X)^2 starting primes in [X,2X+O(log X)] of strings of R+1 consecutive primes congruent to a. Indeed the fixed-q loss in that proof is at worst exp(exp(O_q(R))); for R=c log log log X with small absolute c the exponent in the inner exp is o(log log X), and the loss is at most log X for large X. Equivalently the displayed loss (2q)^exp(CR) is at most log X with Cc<1. No independence of the starts is claimed.

Choose an integer h=ceil(X^(1/15+epsilon/2)) and a reduced class b≠a mod q (q>=4). By [Koukoulopoulos, Primes in short arithmetic progressions, Theorem 1.3](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf#page=3), the number of integer n in [1,3X] for which (n,n+h] contains no prime in class b is O_(q,epsilon,A)(X/(log X)^A) for arbitrary fixed A. To take this fixed modulus in the averaged theorem, set the upper modulus limit Q=q; all the exceptions at this particular q are among the total exceptions. The length hypothesis holds with the theorem's small exponent set to epsilon/4.

Truncate all maximal a-runs to primes in [X/2,3X]. If a truncated run has first and last primes u,v with span L=v-u>=2h, every integer n in [u,v-h] is an exceptional start for the short interval theorem. This run contributes at least L/2 bad starts, which pays for its at most L+1 Maynard starts. These intervals of exceptional starts are disjoint for distinct runs. With A=4, the total contribution of long truncated runs is therefore o(X/(log X)^2).

Every remaining Maynard start belongs to a truncated run of span <2h. It cannot be a run truncated by the ends of the value window: the first prime in [X/2,3X] is <3X/4 and the last is >5X/2 by the prime number theorem, and the Maynard starts are in [X,2X+O(log X)]. In fact such a short run includes neither of those boundary primes; hence its entire support and both adjacent primes are in the window. Each short run accounts for at most 2h+1 starts, giving a count >> X/(h(log X)^2) >= X^(14/15-epsilon) for large X.

The quantitative step is a charging argument on disjoint prime-value intervals. One may not replace the worst-case gap by an almost-all bound without first charging long runs: a single long maximal run can contain many of the sifted starts.

## Where the two rays meet (exact, conditional on dominance)

Take m=3, so the two reduced prime classes mod 6 are a and its complement b. Let a maximal run have s>=1 internal half-gaps u=(u_1,...,u_s), all 0 mod 3. Write L,R for its two adjoining half-gaps. Then L≡-R≠0 mod 3. The two edge losses in [Euler's first-meeting formula](https://github.com/eliottcassidy2000/abstract-structures/blob/89bbeafd4e66268ed02356a9bfe2e97c0ba56e1e/cards/marked-ray-escape/gilbreath-exact-double-cliff-seam.md) are sums of entries from the triangle of u and are both 0 mod 3. Thus if each adjoining gap dominates its edge-loss sum, the first meeting has height |(L-loss_left)-(R-loss_right)| not divisible by 3. This is noncancellation of the two actual boundary pulses, stronger than just exhibiting them separately. The count above does not assert dominance. [Hadamard's two-large-gap construction](https://github.com/eliottcassidy2000/math/blob/25535264e0dc87dcfff61c7decb6e9a844d22fe9/research/gilbreath_quantitative_actual_prime_double_cliffs_20261214.md) has separate input hypotheses; combining them would require retaining the same marked run and controlling both adjacent residue classes.

## Transfer and scope

The [high-spine budget](https://github.com/eliottcassidy2000/math/blob/755cf68f7ec813074a7fdd94e805545e9febfdf1/research/gilbreath_high_spine_sparse_budget_20261214.md) makes these cells usable as *named* nonzero siblings: they cost at least one unit if a proposed high spine actually passes them. They do not guarantee that an arbitrary spine must pass them. The forward goal is a bound for a specified strip of sibling addresses, not just a horizontal total. This does not prove the decreasing cap needed to reach the prime-3 wall, or the all-depth obstruction bounds in [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712).

Archive draws used as proof moves, not numerical analogies: the [Golay centroid chart](https://github.com/eliottcassidy2000/math/blob/03a1583fd7e1fbb725931935be88aa556585fd13/05-knowledge/results/lagrange_golay_89_mathieu_centroid_prime_torsion_seam_20261212.md) distinguishes data at a marked center from a global orbit; keeping each run endpoint labeled avoids pooling coincident residues. The [Lonely Runner Farey witness floor](https://github.com/eliottcassidy2000/math/blob/03a1583fd7e1fbb725931935be88aa556585fd13/07-reflections/zeta2-governs-the-lonely-runner-floor.md) tallies measures on separate intervals; here disjointness is used to charge long runs against the exceptional set. The [Neményi stress cut](https://github.com/eliottcassidy2000/math/blob/03a1583fd7e1fbb725931935be88aa556585fd13/05-knowledge/results/nemenyi_moon_blue_cuts_20261127/README.md) separates a canonical local order from its orientation switch; here separate the orientation of a pulse at the seam from the orientation-free test that it reaches the seam.
