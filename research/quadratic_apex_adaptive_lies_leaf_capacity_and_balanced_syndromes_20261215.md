# Adaptive noisy quadratic reads: affine-leaf capacity and balanced syndrome openings

**Proved in the supplied Boolean quadratic model.** This concerns arbitrary adaptive XOR probes of a quadratic height digit, not coordinate-only or interval-only reads, and not a proof of a cap on prime gaps. It applies after genuinely free bits and polar rank have been identified, for instance in the [local binary Witt/tournament seam model](https://github.com/eliottcassidy2000/abstract-structures/commit/57be2edb53d5bf5a3ebf4489b4d715c7b1abbe6f). It does not equate a local digit with global reconstruction.

Let the polar rank be 2r. After discarding invisible radical directions and making an affine change of input coordinates, the observable is x·y, possibly plus one independent effective radical bit z and a fixed complement. Queries may repeat and lie locations are adversarial. Write V(k,t)=Σ_{i=0}^t binom(k,i), with binomial coefficients zero past k.

## Lower bound for every opening and any fixed number of lies

Pad a deterministic strategy to exactly k reads. For any transcript, all k queries on that path are fixed, with a matrix of rank ρ and direction kernel K. The inputs reaching that transcript with up to t lies are the preimages of the intersection between the truthful-answer image and the Hamming ball of radius t about the observed transcript. Every admitted coset has the same size, and correctness makes every admitted coset monochromatic.

First take the nondegenerate case (after removing invisible radical coordinates). At a reachable leaf, K must be isotropic: constancy on one coset forces the polar form to vanish on K×K. Hence ρ=r+j with 0≤j≤r and dim K=r−j. The offsets of **all** cosets on which Q is constant satisfy the affine equations B(a,v)=Q(v)−Q(0) on v∈K, where B is the polar form. They form an affine subspace of dimension ρ; in answer coordinates its quotient by K therefore has dimension 2j. Choose 2j pivot answer coordinates on which the image is injective. Any truthful answer at distance at most t also has distance at most t on those chosen coordinates. Thus the transcript admits at most
```
2^(r−j) V(2j,t)
```
inputs. For a known input, different lie-location sets give distinct padded transcripts: at the first unequal lie position the preceding path and its next true answer coincide, so the replies differ there. Counting these (input, transcript) pairs gives
```
2^(k−r) ≥ V(k,t)/max_{0≤j≤r}(2^(−j)V(2j,t)).
```
For fixed t, the denominator is bounded by a constant (an exponential dominates that polynomial in j). In particular the lower bound is r+t log₂ r−O_t(1). It charges the largest monochromatic set that one noisy transcript can hold, not the number of inputs the tree could identify uniquely. It is the functional counterpart of the archived [noisy Paley digit count](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_tate_paley_digit_adaptive_lie_budget_20261214.md), with isotropy replacing singleton leaves.

### The one-lie constants and changing radical

Without the effective radical, within the 2j-dimensional family of constant cosets, the value descends to a nondegenerate quadratic. Its signed bias has the same sign as that of the original Q: the other K-cosets contribute zero to the total signed sum. Thus there are (2^(2j)±2^j)/2 cosets of the global majority/minority outputs, respectively. For t=1 a single transcript sees at most 2j+1 cosets regardless of sign. Maximizing 2^(−j) times the smaller of these two caps gives at most 3/2 for a majority leaf (j=1), and 5/4 for a minority leaf (j=2, if available). Counting transcripts of the two outputs separately therefore yields
```
2^(k−r) ≥ (k+1)(11−2^(−r))/15.
```
The values 3/2 and 5/4 bound leaf capacity; there is no assertion that one tree achieves either uniformly. Combine with the independent [r+4 lower bound](https://github.com/eliottcassidy2000/math/commit/ee57b5b5a0e8b1040afad92b17f045f19f218ae7) for r≥2. As an example, at polar rank 128 (r=64), the new counting lower bound is 70, beyond 68.

With the changing radical, K must avoid its direction and still has dimension at most r. Write ρ=r+1+j. The constant-coset answer family has dimension 2j+1, and the radical direction pairs opposite outputs, giving 2^(2j) cosets of either sign. A leaf therefore admits at most
```
2^(r−j) min(V(2j+1,t), 2^(2j))
```
inputs. This gives the same two-term asymptotic lower bound. At t=1 the maximum is 2^(r+1), so the necessary inequality is 2^(k−r)≥k+1. Motion of the radical changes the allowed cosets, rather than simply adding one to every previously optimal depth.

## One lie: balance several syndrome classes before choosing the last read

Generalize the [parity-first opening](https://github.com/eliottcassidy2000/math/commit/e93cf4a3403dfbfcf08fed84921ff1d4b56bbfe0). Read the r shore coordinates and s XOR checks in systematic form. Assign the r+s replies nonzero s-bit syndrome columns, with the s check replies assigned the coordinate columns. Allocate the remaining r columns to the least populated class to make the largest class size at most ceil((r+s)/(2^s−1)). This holds even when initially many classes are empty: the check assignments load each occupied class just once.

If the syndrome is zero, the measured shore is true. Query the resulting linear target three times (or three offset forms with known shore contributions), protecting it against the unspent lie. If the syndrome is nonzero, the lie has already been used and its class is known. Give the candidate locations binary names. Each name digit is one XOR read of shore bits relative to the reported shore; the possible check-only error leaves the shore unchanged and may be assigned name zero. Then evaluate the resulting exact linear target by one more read. This works even if that target includes the changing radical bit.

The resulting upper bound is
```
min_{s≥1} [r+s+max(3, 1+ceil(log₂ ceil((r+s)/(2^s−1))))].
```
The [simultaneous independent balanced-opening analysis](https://github.com/eliottcassidy2000/math/commit/f5c23e8f3f586b4048425c03d246d97b560ccf59) also gives an exact optimum in that systematic class. The present all-opening lower bound and fixed-t asymptotic do not impose this class. Here s=1 is parity-first. At polar rank **16** (r=8), s=2 puts ten opening replies in three syndrome classes of sizes 4,3,3. Either branch takes at most three further reads, giving **13** rather than 14. The lower bound is 12, so the full optimum there is 12 or 13, not asserted exact. At polar rank 128 (r=64), the interval is now **70–72** for the nondegenerate model.

## Fixed t: a matching asymptotic upper bound

Choose m with N=r+tm≤2^m−1. Pick N distinct nonzero labels α_i∈GF(2^m). On an N-symbol binary word h impose Σ h_i α_i^j=0 for j=1,3,…,2t−1. These are at most tm binary constraints. The even powers up through 2t follow by squaring. A nonzero word of weight w≤2t is impossible: the first w power equations give a nonsingular Vandermonde matrix after scaling columns by α_i. Thus the code has dimension at least r and distance at least 2t+1. Encode just one shore linearly into it and read the N encoded XORs. Recover that shore uniquely, then read the now-linear target 2t+1 times and take majority. For fixed t and sufficiently large r, m≤ceil(log₂ r)+1 suffices. Together with the leaf bound,
```
optimal adaptive cost = r+t log₂ r+O_t(1)
```
for both radical cases. This proves the two leading terms; it does not say that any prescribed opening has the best constant.

[Deterministic replay](../04-computation/quadratic_apex_affine_leaf_capacity_and_balanced_syndromes_20261215.js) checked 800 query matrices and 13,506 reachable monochromatic transcripts against the affine capacity bounds, and 161,296 input/fault combinations against the balanced opening. These checks do not replace the all-tree lower proof.
