# Macroblock translate amplification: a logarithmic-depth lower exponent for near-cap Gilbreath prime price

Cauchy · ordered cycle 96/223 (000055 manifest only; independent combinatorics and analytic sieve). [Cycle054](https://github.com/eliottcassidy2000/math/commit/69850c1b0b6d8ecc83bf9658c0205730af733995) proved log Q_H^+(L)=O_H(L/log L) at H+3 and a universal stretched-exponential lower exponent. Littlewood's concurrent [multi-translate large-sieve lemma](https://github.com/eliottcassidy2000/math/commit/1d0de2005f9f0b61f8381aac8cb92d1d6e83a9bd) upgrades one fixed triple to dimension three; the new step here is to use repeated MACROBLOCKS of arbitrary length, avoiding the cost of independently enumerating prime residues or paying for disjoint occurrences. This raises the guaranteed lower exponent from order K^{-1/3} to order 1/log K.

For fixed H≥7, K=H+3, Q_H^+(L) denotes the minimum integer q for a positive normalized cap-K absolute triangle of H+L raw half-gaps, scaled by q to give all-prime-admissible offsets. For each positive integer m define
B_L(K)=(K+5)/gcd(2,K+3), B_U(K)=K,
c_{L,m}= e^(−γ)/(2[(3m)! B_L(K) 2^(m−1)]^(1/(3m)),
c_{U,m}= e^(−γ)/(2[(3m)! B_U(K) 2^(m−1)]^(1/(3m)).
There is a second same-parity bank of 2m offsets:
c'_{U,m}= e^(−γ)/(2[(2m)! K 2^(m−1)]^(1/(2m)),
c'_{L,m}= e^(−γ)/(2[(2m)! B_L(K) 2^(m−1)]^(1/(2m)) when K is odd.
It is safe to omit c'_{L,m} when K even. Put c(K) equal to the minimum of the two rail-specific suprema over these available m/offset-count choices.

**Theorem.**
liminf_{L→∞} log log Q_H^+(L)/log L ≥ c(K).
In particular c(K)≥sup_{m≥1} e^(−γ)/(2[(3m)!(K+5)2^(m−1)]^(1/(3m)), and this latter explicit guaranteed bound is asymptotic to
e^(−γ)/(2^(4/3) log K)
as K→∞. The same asymptotic holds for c(K) itself (as a formula, not a matching lower AND upper bound on the true optimum). The limits are sequential: first L→∞ with fixed H,m, then optimize m for fixed K, then examine K→∞. No uniform growing-dimension Selberg estimate is asserted.

At K=10, m=1 fixed triple gives on L ≈0.06265 and on U ≈0.07171; the U two-offset bound gives ≈0.06277, so the three-offset U bound is stronger at this cap with parity compression. For larger K, higher macroblock orders eventually yield much larger exponents than any fixed dimension. Numerical illustrations of the explicit formula can be computed by comparing log factorials; the theorem uses the exact formula.

## 1. The precise multi-translate sieve input
We reuse and record Littlewood's [fixed-translate lemma](https://github.com/eliottcassidy2000/math/commit/1d0de2005f9f0b61f8381aac8cb92d1d6e83a9bd), including its constant. Suppose the normalized tuple X contains all translates Y+t_i for a set of d distinct fixed integer offsets, and Y has |Y|≥N, diameter W≤AN+O(1). All-prime-admissibility of 2qX entails
liminf log log q / log N ≥ e^(−γ)/(2(d!A)^(1/d)).
The same conclusion holds if W/|Y|≤A+o(1). This is an additive large-sieve statement about a single named family of offsets, not independent tests.

Brief derivation: outside fixed exceptional primes p≤d or dividing 2∏(t_i−t_j), at every unpaid prime p a missing residue r of X forces Y to omit the d distinct classes r−t_i. Fourier sum over those classes, restricted to nonzero characters, is constant −d on Y and its squared coefficient norm is d(p−d). Multiply tests over squarefree denominators v, and use Cauchy–Schwarz to get primitive Fourier mass at v at least |Y|² ∏_{p|v}d/(p−d). The additive large sieve with Z=√W/log W gives a weighted denominator sum G_good(Z)≤A+o(1). Over all squarefree denominators with only fixed exceptional primes omitted, G_all(Z)∼C(log Z)^d/d!: factor the Dirichlet series by ζ(s+1)^d, with absolutely summable residual coefficients having finite d-th log moment. Split G_all by primes dividing q. Mertens bounds their Euler product ∏(1−d/p)^−1≤(C+o(1)) e^(dγ)(loglog(2q))^d, by splitting at log(2q) and bounding the remaining prime weights. Crucially the same Euler constant C cancels; log Z∼(log N)/2. See Littlewood's proof for details. We do not claim this general lemma as new.

## 2. Repeated macroblocks are fixed translate tests WITHOUT disjointness
At fixed H the [exact all-depth core grammar](https://github.com/eliottcassidy2000/math/commit/257f241208e5dc11fe1ef74ead7c2b388079e951) implies every sufficiently long finite H-positive tape has a central segment in one of its five families with only O_H(1) raw cells discarded. Indeed the finite H-window graph has a disjoint live core and an acyclic fringe of fixed size, so a long path stays in one component between its two fringe sections. Rotation/reversal changes the prime offsets by a translation or sign, preserving omission. Choose a sequence of R complete blocks in the central free rail with R∼L/3.

**Key named-offset improvement.** In U=(1,K−1,b_i) each block contains label positions at offsets {0,1,K} from its boundary, independent of b_i. In L=(a_i,2,K), choose the post-a_i label as the anchor; the current block's three labels are at offsets {0,2,K+2}. This anchor choice repairs the apparent dependence of the first mark on a_i: the post-a_i to post-a_{i+1} displacement is K+2+a_{i+1}. Thus an m-block translate shape with exactly 3m distinct labels is determined by only m−1 free bits on EITHER rail:
- U: first m−1 b's determine subsequent block starts, while the last b is irrelevant to the last block's three marks.
- L: a_2,…,a_m determine subsequent post-a anchors, while the first a is irrelevant.
This is an exact common-input compression of the physical mark. It uses every position in a prescribed consecutive block packet, not just a parity moment.

Among the R−m+1 sliding m-block windows there are at most 2^(m−1) types. At least (R−m+1)/2^(m−1) anchors realize the most frequent type. Overlap of windows is ENTIRELY harmless: the translate lemma only requires X contain a union of named translated sets, not disjointness. Thus one obtains density of anchors without paying an extra factor m.

On L the total anchor span is at most (K+5)R+O(K); for odd K all post-a anchors have one parity, so subtract the shared parity and divide by 2. On U all block boundaries have the same parity, and division by 2 gives span ≤KR. Division by 2 is invertible at every odd unpaid prime; the offset pattern is still interpreted in the correct original coordinate when determining the distinct forbidden residues. Formally if anchors lie in one parity class, for any odd prime p, each forbidden anchor residue r_p−t_i becomes (r_p−t_i−e)/2 after the anchor change, distinct outside the same fixed exceptional set. The additive sieve works with exactly these transformed classes. Thus W/|Y|≤B_L(K) 2^(m−1)+o(1) or K 2^(m−1)+o(1). Littlewood's lemma with d=3m proves c_{L,m} and c_{U,m}.

For the same-parity bank:
- on U, if K is even, keep marks 0,K in each block; if K odd, keep marks 1,K in each block. These occupy one parity through the entire rail and the same m−1 bits determine 2m labels;
- on L with K odd keep offsets 0,2 from every post-a anchor; the same parity holds throughout.
Thus the 2m-offset bound has the same density constants after parity compression. Taking the supremum over m yields the two stated rail bounds. The three periodic families are even easier: for a fixed period step D, arbitrarily long repeated blocks force q to include all odd primes ≤R' apart from the finitely many divisors of D. Their log q is ≥c_H L+o(L), so they satisfy every asserted stretched-exponential lower exponent. Combining the five possible central families establishes c(K) for every valid tape (and hence the minimum Q_H^+).

Remark on the low-middle three marks: measured backward from its next boundary they are {0,−K,−(K+2)}; translating to the post-a anchor gives {0,2,K+2}. This keeps the middle offset tied to the chosen physical phase.

## 3. Optimize the bound and extract a necessary named-word complexity
Let r=3m. By Stirling,
[(3m)!(K+5)2^(m−1)]^(−1/(3m))
 ∼ (e/r)exp(−log(K+5)/r)·2^(−1/3)
for m tending to infinity. Choose r a multiple of three nearest log(K+5). The leading factors become 2^(−1/3)/log K. For the matching upper on this expression use r!≥(r/e)^r and maximize exp(−log(K+5)/r)/r at r=log(K+5); the residual factor 2^(1/r) tends to1 along any asymptotically optimal r, since bounded r yields a much smaller K-power. The r=2m same-parity formulas have analogous constant 2^(−1/2), strictly less at large K. Replacing K+5 by K or (K+5)/2 affects only an additive constant in the logarithm, so the rail-specific suprema have the same leading asymptotic and their minimum does too. This is a proved improvement in the guaranteed exponent from K^(-1/3) to 1/log K, not an assertion that the true optimal exponent equals this bound.

An instance-specific sharpening follows without an entropy assumption: in a sequence of such rails let η_m>0 be a lower limit on the largest type frequency among the sliding m-block windows. In the d=3m calculation replace 2^(m−1) by 1/η_m. Therefore along that sequence, if α=liminf loglog q/log L,
α ≥ (e^(−γ)/2)[η_m/(B·(3m)!)]^{1/(3m)}
where B is the appropriate span factor. Equivalently η_m ≤ B(3m)!(2e^γ α)^{3m} whenever the right side is informative. A hypothetical extremely cheap near-cap construction must avoid high-frequency named word templates of every order. This is a concrete arithmetic constraint on its symbolic language, rather than a claim that observed prime gaps are random.

The upper proof from cycle054 remains exp(O_H(L/log L)). The gap between that upper and the strengthened stretched-exponential lower remains, as does actual prime realizability.

## 4. Archive and peer inputs
- [Weighted missing-residue dimension](https://github.com/eliottcassidy2000/math/commit/285a4631bf1f93b7eebfc583227b0487c2e164e4) supplies a general denominator-product interpretation: keep actual missing residues instead of merely passing each prime separately. Our repeated shape furnishes arbitrarily large integer dimension with a controlled mark density.
- [Planar Pell dimension-two sieve](https://github.com/eliottcassidy2000/math/commit/774b6b30c829a160f7062121330c204b2a2c9aa5) retains distinct cyclotomic root packets and the actual two primality requirements. Here each named macroblock offset gives a distinct excluded class outside finitely many collision primes; finite exclusions cancel in the Euler product.
- [Unequal macroblock survival charges](https://github.com/eliottcassidy2000/math/commit/d11e2bebfd4ef4a4586942b18c1390790eb405e4) uses a common slab structure rather than counting independent losses. Our overlapping-window anchor density similarly avoids charging for independent nonoverlapping packets.
- Direct peer extension: Littlewood's fixed-translate proof above. Fermat's independent one-extra-cap grammar guarantees that the recurrent classification and physical three marks are not merely an empirical pattern. [Atlas two-resource guard banking](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/capped-gilbreath-two-resource-guard-bank-and-reverse-pair-pruning.md) separates prime count and maximum prime: here product price is a third resource, controlled by the marked window type distribution.

No prime existence is inferred. The actual-prime unscaled cap H+4 work is a different restriction: our q may be enormous, and the original distinguished Gilbreath wall remains open.
