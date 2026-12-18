# Five uniform slots for a cubic total and a fixed index sum

For any cubic f over Q and all sufficiently large primes p (excluding denominator and leading coefficient primes), every pair of targets for sum x_i and sum f(x_i) has a probability law on five indices modulo p^a whose individual marginals are exactly uniform, for every a. Consequently any periodic bank of density >4/5 contains five distinct positive indices achieving both prescribed congruences modulo any product of such prime powers. No height assertion. This improves the two-mark row of the [four/six/eight coupling](https://github.com/eliottcassidy2000/math/blob/127f6ba560bc8964f4cb7c0b4c7743ae0bf1b998/research/pollock-uniform-marginal-four-six-eight-slot-crt-couplings.md), using the [three-slot exceptional-fiber correction](https://github.com/eliottcassidy2000/math/blob/d317142c6a492f6df33978f151eec2b5e9c52683/research/pollock-three-slot-uniform-crt-isolate-the-exceptional-cubic-fiber.md).

Translate the variables to depress the cubic, then subtract its linear and constant contributions using the fixed sum. Write the resulting equations as sum x_i=S and sum x_i^3=Q. The following estimates are uniform in S,Q.

## Count the fibers before moving weights

With one fixed coordinate x, the remaining four have sum s=S-x and cube sum t=Q-x^3. Split into labeled pairs (u/2+h,u/2-h) and ((s-u)/2+j,(s-u)/2-j). Their second equation is
```
3u h² + 3(s-u) j² = t − [u³ + (s−u)³]/4.
```
For both coefficients nonzero, a binary quadratic form has p+O(1) solutions when its right side is nonzero, and at most 2p when it is zero. For s nonzero, the right side is a quadratic in u with nonzero leading coefficient, so at most two values are exceptional. The at-most-two one-coefficient slices each give at most 2p points. If s=0 and t≠0, all u≠0 give p−1 points (split forms at nonzero value), and the u=0 slice gives none. If s=t=0, all u≠0 give 2p−1 and the u=0 slice gives p². Thus the four-index count is p²+O(p) except at the single possible hub x=S when Q=S³, where it is 3p²−3p+1. The factor three rather than two matters for the positivity margin.

With two fixed coordinates x,y, the remaining three have sum s=S−x−y and cube sum t=Q−x³−y³. Their equation is
```
(s−u)(s−v)(u+v) = (s³−t)/3.
```
At nonzero right side the plane cubic is absolutely irreducible. A line factor would have to have one of the three directions at infinity given by the leading form uv(u+v). On such a line one of the three affine factors is constant and the other two are nonconstant; the product cannot be a nonzero constant. The [Lang–Weil bound](https://www.jstor.org/stable/2372655) gives p+O(√p) affine points uniformly. At zero right side there are at most 3p. For a fixed x, the latter case is a quadratic equation in y with nonzero leading coefficient unless x=S. For x=S it never holds if Q≠S³, and always holds if Q=S³. This is the same single hub as in the four-index count.

## Remove repeated hubs and solve for exact marginals

On the solution set remove tuples containing the hub more than once (if it exists) and tuples with fewer than three distinct squared coordinates. Every remaining tuple has full Jacobian rank two even after any one coordinate is pinned, since the columns are (1,3x_i²). The removal costs O(1/p) in each marginal ratio: fixing a hub together with any other hub leaves a three-index fiber of size ≤ (3+o(1))p; fixing a nonhub with two hubs leaves a two-index fiber of size ≤p by the first linear equation. For the rank deletion, fix x, choose one additional square in at most p ways and each of the other four inputs in at most four ways. Divide the bounds by p².

Scale uniform product weights on solutions by p². Let c(x) denote the one-index marginal ratio and K the symmetric averaging operator for a second index given a pinned first one, so its kernel is the good three-index count divided by p. Its row sums are c(x). The preceding estimates give c=1+O(1/p) off hub and c=3+O(1/p) at the hub. Let P be averaging with normalized counting measure. Away from the hub row and column the untrimmed K differs from P by O(1/√p) at all except at most two positions per row and column, where it is bounded. The Schur bound gives O(1/√p) operator norm there. The hub row and column contribute O(1/√p) in Hilbert–Schmidt norm because entries are bounded and they occupy O(1/p) of all pairs. Deletions cost O(1/p) by the symmetric nonnegative Schur bound on their lost row sums. Thus ||K−P||₂→₂=O(1/√p), and K has bounded pointwise kernel.

Solve (cI+4K)h=1−c. The operator is positive definite for all sufficiently large p, by comparison with cI+4P. The right side has normalized L² norm O(1/√p), hence so does h. The bounded kernel then gives Kh(x)=O(1/√p) uniformly. The equation gives h(x)=O(1/√p) off the hub and h(x)=−2/3+O(1/√p) there. So the new weight 1+sum h(x_i) is everywhere positive on the good tuples: each contains at most one hub. By symmetry and the equation, all five marginals are exactly uniform.

For p^a put the uniform law on the solution lifts of each good tuple. The full-rank minor avoiding any pinned coordinate gives p^(3(a−1)) lifts and p^(2(a−1)) above each lift of that coordinate. Thus it keeps every marginal uniform. CRT over the prime powers and a uniform extra lift to the bank's common period preserve uniformity. The probability of any of the five indices missing the bank is at most 5(1−density). Take distinct positive representatives in separate period blocks.

## What the marked register buys

The useful distinction is not just whether a three-coordinate fiber factors. It is *who can see every factorization*: once the exceptional pin is kept on the two-mark seam, the rest of the exceptional graph has degree at most two. That is the two-mark counterpart of keeping the first-hit front rather than pooling orange cells in the [Gilbreath dyadic mask](https://github.com/eliottcassidy2000/math/blob/6c2a364ed004273df964362576f72ffc105d0344/research/gilbreath-three-one-pascal-normal-form-proof.md). The transfer is a proof design, not a prime-gap estimate. A natural next test is two pinned indices with both lower moments fixed, where the residual consecutive moment equations replace the three-line fiber.
