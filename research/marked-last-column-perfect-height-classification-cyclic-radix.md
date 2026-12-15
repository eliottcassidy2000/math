# Exact classification of perfect-height cyclic marked charts

[Hadamard's marked last-column example](https://github.com/eliottcassidy2000/math/blob/513cdf1a48cb2f0288b80c6214c89943bfd2e416/research/marked-global-frame-height-covering-radius-and-identical-local-smith.md) gives both tall and short kernels with exactly the same local Smith lists. In its cyclic family one can classify *all* charts attaining the perfect box lower bound. This pins down the simultaneous named-coordinate condition at every prime, including composite radix.

Fix s≥2 and d≥1, and let a_1,…,a_d be arbitrary coefficients modulo N=s^d. In any prescribed intervals I_j of s consecutive integers (for instance balanced digits), the cube I_1×…×I_d maps bijectively to Z/N by v↦Σ a_j v_j iff, after a permutation,
```
gcd(a_j,N) = s^(j−1) for j=1,…,d.
```
For odd s this precisely classifies marked cyclic charts of index s^d whose worst minimal integral height equals the volume lower bound (s−1)/2 in the named ℓ∞ norm. For even s the bijection statement is about a specified s-by-…-by-s digit box; it does not claim to classify every chart reaching integer radius floor(s/2), where the centered box has s+1 choices per coordinate.

## Prime-character intervals force the local slots

Translation of the intervals only translates the output, so use digits 0,…,s−1. If the map is bijective, every nontrivial character has zero sum across the box. The sum factors into products of the d geometric sums Σ_(t=0)^(s−1) χ(a_j)^t. A factor vanishes iff the order of χ(a_j) is nontrivial and divides s.

Fix p^b||s. Give coefficient a_j the capped valuation v_j=min(v_p(a_j),bd). Across the characters of pure order p^r, r=1,…,bd, this coordinate kills precisely the interval v_j+1≤r≤v_j+b, clipped to [1,bd]. The d intervals have at most b entries each and must cover bd levels. Hence they are disjoint, untruncated, and tile in their natural order, giving local valuation slots 0,b,…,b(d−1) in some permutation at every p. Separate prime information does **not** yet say that the permutations match.

## One primitive mixed character synchronizes the slots

Now take a primitive character of order s^d itself. A vanishing factor requires the order of χ(a_j) to divide s, so at every p|s the same a_j lies in the last local slot b(d−1). By the preceding conclusion its order is exactly s. Its digit multiples run once through the unique subgroup of order s. Modulo that subgroup, the remaining d−1 coordinates must map their box bijectively to the cyclic quotient of order s^(d−1): every fiber count downstairs is the number of tuples in those other coordinates, and distinct such tuples in one quotient fiber would have overlapping translates of the whole subgroup upstairs. Induct on d. This synchronizes all the named prime slots, not merely one common index.

Conversely reorder the coordinates by the displayed gcd chain. Solve a_1 v_1 = target mod s using its invertible coefficient and the unique representative in I_1, subtract, divide by s, and repeat. Every step preserves the same integer lift equation. When s is odd and radius (s−1)/2 is attained, there are exactly N points in the centered radius box and N target classes; its surjection is therefore a bijection, giving the height classification.

For example the primitive cyclic row (1,s,…,s^(d−1)) is only one of the optimal charts: any unit twist separately on each radix layer is allowed. But if just the valuation orders at two primes disagree, separate local optimality does not imply this joint optimum. For s=15,d=2, the coefficients (3,5) have locally correct slots over both 3 and 5, but in opposite order. Their map mod 225 is surjective on the unrestricted integer lattice and has the same Smith data. It cannot have height seven: the primitive mixed character does not vanish on either one-dimensional 15-digit factor.

Archive transfers: [guarded Ferrers digits](https://github.com/eliottcassidy2000/math/blob/2ff2e0c78e91a06309b7de5be811e97ea46714db/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) keep each digit separately marked; [the pure-prime versus common divisor profile](https://github.com/eliottcassidy2000/math/blob/ad4b13e4d8ba923c86895203cf8a43a0fe467cce/research/witt-scalar-multiple-subfield-norms-divisor-profile.md) motivate distinguishing pure and mixed characters; [one height on one marked lattice](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) motivates ruling out the wrong named permutations rather than quotienting them away. This is a classification in the prescribed abelian chart, not a height theorem for the full arithmetic construction.

## A large penalty even when every pure-prime test is optimal

More generally, choose coprime odd integers a,b≥3 of comparable size, put s=ab, d=2, and use the row (a,b) modulo s². The pure-prime valuation slots are optimal at every prime of s: for a prime dividing a, only a occupies its upper slot, and for a prime dividing b it is the other way around. Nonetheless its exact height is asymptotically s²/(2(a+b)) when a and b grow comparably, of order s^(3/2) rather than s.

The lower bound is R≥(s²−1)/(2(a+b)), since all readings on a radius-R box are integers in [−(a+b)R,(a+b)R]. For the upper bound take a centered integer target t modulo s². Choose x in the congruence class a^(-1)t mod b nearest to t/(a+b), and put y=(t−ax)/b. The two deviations from t/(a+b) are at most b/2 and a/2 respectively. Thus R≤s²/(2(a+b))+max(a,b)/2, proving the asymptotic. This is a polynomial-scale price for a mixed-prime slot disagreement, even when no individual prime detects a bad slot ledger.

At (a,b)=(3,5) the exact radius is 15: at radius 14 the target 111 cannot be reached (the maximum 112 cannot be reduced by 1 inside the box, and the other centered representative −114 is outside its range); at radius 15 the finite three-class check covers every t∈[−112,112]. To perform that check, fix y in its required residue class modulo 3. Successive allowed y values shift the 31-term step-three interval of 3x+5y by only 15, so those intervals overlap, and their endpoints cover the centered targets of that residue.
