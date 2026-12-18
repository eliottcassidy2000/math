# Exact four-, six-, and eight-slot couplings across arbitrarily many primes

A [two-slot CRT obstruction](https://github.com/eliottcassidy2000/math/commit/9f059d9cdae6b2ee1a010dc293090de55d1d06c2) allows an arbitrarily dense periodic bank to miss a chosen sum modulo a many-prime modulus. The following construction shows what defeats that obstruction: **not just nonempty local solutions, but a probability law on local solutions with each physical index exactly uniform**.

Let f be any one of the five cubic figurate polynomials. Use a periodic bank of positive indices, of density rho. For each row below, if rho>1−1/k, every prescribed target vector modulo any integer supported on the indicated primes has a representation by **exactly k distinct admitted indices**:

| Marks of one index | k | Primes allowed to arbitrary powers |
|---|---:|---|
| f(n) | 4 | p>2^12 |
| (n,f(n)) | 6 | p>2^24 |
| (n,n²,f(n)) | 8 | p>2^24 |

The one-mark row can also include powers of 3 for T/O/D and powers of 2 for O. These are unrestricted-modulus **congruence** guarantees with no positive-index height window. The thresholds in the table are sufficient, not asserted optimal.

## 1. Smooth solutions with every marginal fixed

Let V=F_p^m (m marks), and let mu be the pushforward of a uniform physical index in F_p under its mark map. Write k=2m+2. For a prescribed target v, start with independent uniform indices conditioned by the vector equation r(x_1)+...+r(x_k)=v, initially using the unnormalized density factor p^m. Exclude the following singular configurations:

* m=1: fewer than two noncritical indices for f′.
* m=2: fewer than three distinct f′-values.
* m=3: fewer than four distinct indices.

On every remaining solution, after fixing any one coordinate, the Jacobian on the other coordinates has full rank m. This is immediate for the first two rows, and in the third it is the three-point Vandermonde determinant times a nonzero constant.

Write c(x) for the unnormalized marginal ratio relative to the uniform physical measure, and adjust the density on the good solutions by
```text
1 + h(x_1)+...+h(x_k).
```
Its new marginal ratio is c+Th, where T is the linear conditional averaging operator on that sum. We solve c+Th=1 in sup norm.

By the [Weil polynomial exponential-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/), every nontrivial Fourier coefficient of mu has magnitude at most 2/sqrt(p): every nontrivial linear combination of the listed marks is nonconstant of degree at most three. For m=1, max mu≤3/p and the sum of squares of the nontrivial Fourier coefficients is at most 2 (Parseval). For m≥2 the mark map is injective, so max mu=1/p and the sum of nontrivial Fourier squares is p^(m−1)−1. Define
```text
delta = sup_z |p^m mu^(k−1)(z) −1|.
beta  = sup_z E_x |p^m mu^(k−2)(z−r(x)) −1|.
```
Using the bounds above in Fourier inversion gives delta≤4/sqrt(p) for m=1, and ≤2^(2m−1)/sqrt(p) for m=2,3. For beta use Cauchy–Schwarz, max mu, and Parseval applied to mu^(k−2). This gives beta≤2 sqrt(6)/sqrt(p) for m=1, and ≤2^(2m−1)/sqrt(p) for m=2,3.

Here are details of the singularity deletion, uniformly in one pinned index and the target. Let eta bound its removed marginal ratio. For m=1 with the pinned index critical, at least two of the three others are critical to be rejected: prescribe that critical pair at cost at most (2/p)^2, and solve the remaining scalar value at cost at most 3/p. Sum over the three pairs and multiply by p. With the pinned index noncritical, all three must be critical and p(2/p)^3 is smaller. Thus eta=36/p² works. For m=2 with one index fixed, the second slope class has at most p choices; both slopes have at most four input preimages in total. There are at most p·4^5 rejected ordered tuples before the equation, giving eta≤4^5/p². For m=3, the two additional possible values have at most p² choices and the other seven indices each have at most three choices, giving eta≤3^7/p².

Compare T to Lh=h+(k−1)E(h), with expectation over physical indices. Directly splitting the coordinate being pinned from the other k−1 coordinates gives
```text
||c−1||∞ ≤ delta+eta,
||T−L||∞→∞ ≤ delta+(k−1)beta+k eta.
```
For the unrestricted averaging the first term is the pinned coordinate's marginal fluctuation; the second bound comes from replacing the (k−2)-fold convolution by its uniform value when one other coordinate is also fixed. Excluding bad tuples costs at most k eta in operator norm. The reference inverse is L^−1 z=z−(k−1)E(z)/k, of norm at most 2−1/k. The displayed constants imply, for the prime cuts in the table,
```text
||L^−1|| (delta+(k−1)beta+k eta) < 1,
||L^−1||(delta+eta) / [1−||L^−1||(delta+(k−1)beta+k eta)] < 1/k.
```
For example in the first row use sqrt(p)>64: the denominator exceeds 0.48 and the numerator is less than 0.110; their ratio is <0.23. In the last row sqrt(p)>4096, delta and beta are <1/128 and the eta term is negligible at the displayed precision. A Neumann inverse now gives h of norm <1/k. The adjusted density is positive, and the symmetry makes every one of the k marginals exactly uniform. The total is one because any marginal totals one. In particular this is not just a lower bound on the number of representations.

## 2. Keep the same marginals under Hensel lifting and CRT

Above a good solution modulo p, put the uniform law on all solutions reducing to it modulo p^a. Each such fiber has p^((a−1)(k−m)) elements: choose all but m lift coordinates freely and use a full-rank Jacobian minor to solve the last m uniquely. After fixing **any single lift coordinate**, there is still a full-rank minor among the others, so exactly p^((a−1)(k−m−1)) completions remain. This is why we deleted the indicated singular configurations: ordinary nonsingularity without the pinned-coordinate condition is insufficient. Thus every physical coordinate stays uniform in its entire lift class.

Take a product of these local laws over primes. Use CRT and, if necessary, an independent uniform lift to a common period of the bank and the mark modulus. Each physical coordinate is uniform over that period. The union bound gives probability at least 1−k(1−rho)>0 that **every** coordinate lands in the bank; no inter-coordinate independence inside a local law is needed. Realize the k output labels at distinct positive indices by taking each from a different full period block.

For O at 2 and T/O/D at 3, the [exact local branch histograms](https://github.com/eliottcassidy2000/math/commit/93f40af7d4254aa612009be99ebdbc2c356f601f) give uniform output law at every precision, using a full input period. Choose k−1 output labels independently uniform and let the target determine the last, then choose each physical index uniformly inside its inverse fiber. This yields the same required marginals and may be tensored with the good-prime laws.

The proof moves come from keeping the target reflection in [Erdős #361](https://arxiv.org/html/2612.28414v1), the shared-reference requirement in the [Markov seam session](https://github.com/eliottcassidy2000/math/commit/6ce6f673ced5304e4689f481c4368591c0f6a46d), and the difference between a rational chart and a single simultaneously liftable marked frame in the [Lichtenbaum Artin test](https://github.com/eliottcassidy2000/math/commit/77bd0a57b450b950b1d88f2fcff0908f847a4b96). The analytic input is finite-field square-root cancellation, not an assumption about GRH or the claimed special-value proof.
