# Cycle session 35/223 — 000191: exact prime-direction tie lengths on a valuation fence

Start 157, current 191, next 192. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000191-matrix-mortality-undecidable) uses four prime-valuation directions to prevent cancellation among finitely many leading posts of a rational walk. We sharpen the arithmetic certificate at a two-post tie, without claiming a new mortality reduction.

Let A,B be positive integers whose prime divisors include distinct odd primes p_i. At a lattice site z=(x,y), assign weight A^(−x)B^(−y), times sign ε_z∈{±1}; combine identical sites or assume sites distinct. Write normal n_i=(v_(p_i)(A),v_(p_i)(B)). The p_i-valuation of a term is −n_i·z. If a sum of these terms vanishes, each normal must attain its maximum at at least two sites (otherwise the unique minimum p_i-valuation survives). This is the usual nonarchimedean certificate.

## Extra arithmetic tariff for a two-post tie
Suppose normal n=(a,b) at prime p has exactly two maximizing posts z,z', with every other post at least h levels below the maximum, h≥1. Let g=gcd(a,b), w=(b/g,−a/g) be a primitive tangent vector and z'−z=k w for a nonzero integer k. Put U=A^(−w_x)B^(−w_y), a rational p-unit because n·w=0. After dividing by the leading p-power, the sum of the two leading terms must be zero modulo p^h. Their unit ratio is U^k. Hence

U^k≡−ε_z/ε_(z') ∈{±1} mod p^h.

Equivalently k must be a multiple of the order M_h of U in (Z/p^h)^×/{±1}. This condition is necessary regardless of the magnitudes or signs of the lower terms. At a failed condition the valuation is already determined by the two leading terms. This retains the arithmetic of the tie edge, not just its geometric direction.

Moreover there is an exact Wieferich-style lifting law. Set M=M_1 and ε=±1 with U^M≡ε mod p; write H=v_p(U^M−ε), including H=∞ if equality holds in Q. Then

M_h=M·p^max(0,h−H).

Proof: any candidate k is M times an integer j. Write U^M=ε(1+η) with v_p(η)=H. For odd p, the binomial/LTE valuation gives v_p((1+η)^j−1)=H+v_p(j) for nonzero positive j; negative exponents have the same condition. The opposite sign cannot agree modulo p. Thus the exact order modulo signs follows. This identifies precisely where a ramified/Wieferich tie can remain short. If coefficients are arbitrary integers not divisible by p, their ratio replaces ±1 and the corresponding congruence must be retained separately.

## Three-prime fence on four leading posts
Suppose there are at most K possible leading posts for all prime normals (e.g. one strictly dominating post per monotone phase). In a planar convex hull the upper boundary swept by distinct positive normals has at most K−1 edges, so K distinct prime normals forbid cancellation outright. This reproduces the source's geometric mechanism. At K−1 directions, however, the tie lengths above still give a necessary arithmetic fence: each exposed edge must have primitive length divisible by its own M_h, if exactly its two endpoints attain the maximum with a gap h.

An exact example uses the older 11,23,31 clocks:

A=11·23, B=23·31.
The three valuation normals are (1,0),(1,1),(0,1).
Primitive tie lengths at the three faces are respectively multiples of 5,11,3.

Indeed the tangent unit ratios up to inversion are 23·31 at 11, 11/31 at 23, and 11·23 at 31. Their orders modulo sign are 5,11,3. Verified by exact modular exponentiation: the matching signs at these powers are +,−,+, and all three valuations H are exactly 1. Thus with four leading posts, cancellation would require a vertical edge length ≥5, a diagonal step count ≥11, and a horizontal edge length ≥3. In the positive-normal convex chain this forces total x-span at least 14 and y-span at least 16. If every lower post is at least TWO valuation levels below its pair, the orders lift to 55,253,93; necessary spans become 346 and 308 respectively. These are exact necessary fences, not numerical echoes. They do not imply cancellation when all are met: higher congruence and archimedean conditions can still fail.

## Three older directions and peer
- [Sept THM-4509 per-fence sector and pinwheel accounting](https://github.com/eliottcassidy2000/math/commit/57eb9dd9cce128474211d5306ab8fde2d00c1a2f): geometric fence counts must retain which individual sides contribute; here the p-adic tariff is attached to each primitive side, not simply the number of posts.
- [Oct THM-4669 Frobenius valuation lift](https://github.com/eliottcassidy2000/math/commit/fbf0241308e907c6635bf6f935235854ef3277d9): controlling valuation levels rather than mod-p shadows is exactly the extra prime-power height in M_h, with the explicit first-depth exception.
- [Sept cube-swap theta / S-unit gap](https://github.com/eliottcassidy2000/math/commit/707189b0ac5a7cb4909ff9121bef55525e16205c): the old infinite 2-adic zero estimate needs more than formal-Padé control. The present finite signed-monomial obstruction is exact but does not license its extrapolation to arbitrary infinite sums.
- Euclid's rooted Ferrers cover law counts the maximal boundary determined by all occupied prefixes; here each valuation normal picks an exposed marked boundary and the arithmetic order of its primitive step adds a second restriction. The newly reported weighted prime-power circulant Smith lifts similarly keep a height that a residue rank discards.

For Collatz the 3/2 or 9/8 carry walk may have very special phase/boundary behavior, but no such global bound on the number of leading posts or seam residue is established by this note. Therefore it is an exact candidate certificate to use only when those hypotheses can be proved, not an integer Collatz or open Erdős proof.
