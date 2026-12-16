# Counting the infinite mixed-train limit fibers

Keep the [closed-ray model](https://github.com/eliottcassidy2000/math/blob/ce5db302adfddd27065a1993f181402d5d6fee4c/research/gilbreath-infinite-doubling-train-limit-spectrum-closed-ray.md): the 770 width-eight prefix is fixed, later blocks are full, the marks are 90 mod 120, every seam requires D_(j+1)>2D_j, and all finite prefixes pass every prime wheel. Let N_j(L) count distinct legal prefixes of length j that extend to a train with normalized limit L. Let L_* be the least possible limit. Natural logarithms are used.

**Interior limits.** For each fixed L>L_*,
```
log N_j(L) = (log 2) j²/2 − j log j + O_L(j log log j).
```
In particular there are continuum many completions for each interior limit, with this same prefix-count asymptotic even after any fixed prefix that admits some completion with limit strictly below L.

**The minimum limit.** At L=L_* the prefix count is at most exp(O(j log j)). Thus the leading quadratic-log entropy drops to zero at the endpoint, even though the endpoint is attained.

These count synthetic all-wheel admissible tapes, not consecutive primes, and distinguish entropy of a fiber from mere existence of the normalized limit.

## Upper bound for an interior fiber

For each integer mark D_i attach the half-open real interval ((D_i−1)/2^i,D_i/2^i]. Strict integral doubling makes such intervals ordered from each coordinate to the next: D_i−1≥2D_(i−1). They lie in [0,L] for a prefix extendible to L. Distinct prefixes give disjoint rectangles of volume 2^(−Σ_(i=4)^j i), inside the ordered simplex of volume L^(j−3)/(j−3)!. Comparing volumes proves the desired upper bound with error O_L(j). The congruence-120 grid can change the linear term, but not the factorial term of the simplex bound.

## Matching first two terms inside the ray

The quantitative one-step sieve in the linked closed-ray proof gives more than existence in polynomial windows. From any legal prefix and any interval of length X≥j^A, for fixed sufficiently large A, it gives at least cX/(log j)^8 legal next marks (when the interval is strictly above the local doubling threshold). This follows by keeping one omitted residue at every relevant prime, imposing at most eight forbidden classes per prime in the 120-grid, and using the main term at density at least c'(log j)^−8. The error from the fixed polynomial sieve level is independent of X and is smaller than half the main term in sufficiently long intervals. Newly relevant primes have a missing old address by cardinality. The constants are uniform in the prefix and the location of the interval.

For a target L>L_* use an existing completion with smaller limit until some sufficiently large level. At every later i require the normalized deficit L−D_i/2^i to lie in
```
[1/log i,  1/log i + 1/(2i(log i)^2)].
```
These intervals decrease strictly and tend to zero, because 1/log(i−1)−1/log i≥1/(i(log i)^2). The old lower-limit prefix can enter the first such interval once it is far enough along. Every choice in each later interval obeys strict doubling. The physical interval length is 2^i/(2i(log i)^2), so the sieve leaves at least a constant times 2^i/(i(log i)^10) children at each node, uniformly. Every path in this tree has exactly limit L. Multiplying the child counts gives the claimed lower bound, and an infinite binary subtree gives continuum many paths.

## Why the endpoint cannot have comparable entropy

For **any** legal j-prefix, a cheap legal extension has normalized limit at most D_j/2^j+Cj^A/2^j by the linked uniform one-step estimate and a geometric tail sum. Therefore a prefix extendible to L_* must satisfy
```
L_*·2^j − Cj^A ≤ D_j ≤ L_*·2^j.
```
Apply this at every earlier depth as well. There are at most polynomially many options for each coordinate, hence exp(O(j log j)) prefixes overall. No uniqueness of endpoint completions is needed.

Archive analogies: the two Vieta boundaries keep the dependent prefix term; matrix path entropy keeps the middle address before multiplying; and whole-boundary cooling distinguishes an exact continued prefix from an independently admissible suffix. This proof uses the previously established sieve density, not any transfer of those other systems to primes.

## Any prescribed later mask word at one interior limit

After an initial full-only segment sufficiently long for L, each subsequent mask can independently be prescribed to be full or even alternating. Use mark E≡210 mod 840 for a full block and E≡410 mod 840 for an alternating block with filler 10. At 2 and 5 nothing changes. At 3 full blocks are stationary and the alternating pair visits only the old classes 0 and −1 and returns to zero. At 7 the original prefix ends at zero, already visits 4, and misses 3. The full step is zero, and the alternating marked step −10 visits only 4 and 0, with zero return after the pair. Every legal full continuation of the original prefix necessarily uses zero mod 7 (eight repetitions of a nonzero step would fill it), so the initial lower-limit train can be retained.

For any p≥11, each new address is affine in E with a nonzero coefficient 1 through 8 (full), or 1 through 4 (alternating). Preserving a named omitted address forbids at most eight residues and cannot forbid an entire prime wheel. The 840-grid does not constrain any of these primes. Thus either specified mask has the same uniform interval-density bound, while its local mark must satisfy the same strict inequality E>2D. The same deficit tunnel yields the same entropy asymptotic for every prescribed subsequent mask schedule, at each L>L_* of the full-only model. The endpoint theorem is still for the full-only model; the expanded mixed model might have a smaller endpoint.
