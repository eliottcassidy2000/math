# Randomized cap-two forecasts have a sublinear state-count exponent

**Result.** Fix divided-bit bias q∈(0,1), q≠1/2, and fair input parity in the cap-two Gilbreath model. Put q*=min(q,1−q). At every known cut, the full conditional future laws, uniformly over all attainable histories, admit mixtures of a common bank of
```
O_q( (1+log(1/ε))² ε^(−α(q)) ) states,
α(q) = 2/[3−log₂((2−3q*)/(1−q*))] < 1 .
```
At q=1/4, α=0.88376915… . This improves the deterministic exponent 1 without matching the [common-information lower bound](https://github.com/eliottcassidy2000/math/commit/33dd8733cf57bcc8e9de558085e97a7f566cfd4d) 0.609526… . The mixtures may depend on the full observed history and the cut. This is not an online updater or a prime-gap claim.

## A bank of product noise laws, uniformly in the input address

Let x range over binary length-m words. We need to approximate every law K_x of x XOR B, where B has independent Bernoulli(q*) coordinates. Set p=(1−sqrt(1−2q*))/2. Take W uniformly fair, and conditionally on W generate X and Y independently through Bernoulli(p) flips. Then X is uniform and the true conditional kernel Y|X is K. This is the standard common-bit representation; the [soft-covering idea in Cuff's channel-synthesis proof](https://arxiv.org/abs/1208.4415) motivates replacing the full latent bank by a sampled one. We use an elementary second-moment estimate and an XOR-translation step because the needed error is worst-input, not average.

Sample D independent vectors Wᵈ and let Q be the uniform mixture of their conditional product laws of (X,Y). Let P denote the exact joint law. Independence and Cauchy–Schwarz give
```
E TV(Q,P) ≤ (1/2) sqrt((A^m−1)/D),
A = Σ_(x,y) P(x,y|W=0)² / P(x,y).
```
Indeed the expectation of the sum of squared density differences divided by P is (A^m−1)/D. Global bit complement gives the same A at W=1. The two equal outputs have numerator amplitudes u=(1−p)² and v=p², so u+v=1−q*, uv=q*²/4, and the unequal outputs each have amplitude q*/2. Therefore A=2(u²+v²)/(1−q*)+q*=(2−3q*)/(1−q*). In particular A<2.

Choose one bank attaining the expected joint-TV bound Δ. Its conditional law Q(Y|X=x) is a mixture of the same D Y laws (Bayes weights). Averaged over uniform x, its row TV is at most 2Δ: inserting the true uniform X marginal before taking TV costs at most the X-marginal error. At least half the rows have TV ≤4Δ. Because K is XOR-equivariant, a translated bank covers precisely the translated good set to the same accuracy. A union of m+1 translates covers every input: m+1 independent uniform translations miss some address with probability at most 2^m·2^(−m−1)<1. Use one covering copy for each x. Thus (m+1)D laws suffice with uniform error at most 2sqrt(A^m/D). For q>1/2 complement Y after this construction to obtain the original kernel.

## Geometrically price the gate lengths

This is the [exact marked all-even gate](https://github.com/eliottcassidy2000/abstract-structures/commit/90ad63ed54a83c21fe30e900de4178decedf39a8). If the past already has a 1, its future is fresh fair, which needs just one law. Otherwise let J count the fresh even inputs before the first odd input. J is independent of the history and has mass 2^(−m−1) at m. Given J=m, the future consists of an all-even prefix of length m, then the first 1, then fair bits independent of that prefix. Inverting the unitriangular fresh Pascal block on the first m outputs makes its law precisely K_x for an appropriate decoded old-offset word x. This does not require a dyadic cut: the old influence is an offset vector, and the fresh block always has diagonal 1. The decoder or its inverse is fixed for a given cut and length, so projecting the synthesized BSC law back to actual outputs does not increase the error.

Choose L=ceil(log₂(2/ε)) and T=ceil(α log₂(C/ε)) for a constant C depending only on q. Approximate the discarded event J≥L arbitrarily; it costs at most ε/2. For each m<min(T,L), store all 2^m conditional laws exactly. For T≤m<L use a separate translated bank with D=2^T. The error from all these later layers is at most
```
Σ_(m≥T) 2^(−m−1)·2sqrt(A^m/2^T)
  = [1−sqrt(A)/2]^(−1) · 2^(−T(3−log₂ A)/2).
```
The exact short banks sum to at most 2^T; the later banks use at most Σ_(m<L)(m+1)2^T=O(L²2^T). Add the two trivial laws for the discarded tail and the already-odd histories. The bank consists of common *future laws*, including their stratum label. Mixing across strata with their exact geometric weights costs no additional states. With C large enough the displayed total error is below ε uniformly in the cut and history.

**Interpretation.** At the short strata, the rare-event weight does not buy enough accuracy, so keep exact addresses. At the long ones, a sampled bank of conditionally independent laws suffices, and the gate's small mass pays for their nonzero errors. The state exponent above is achievable, not asserted optimal. A sharper uniform channel resolvability exponent or a construction sharing laws between stopping lengths could potentially improve it.

## At q=1/4 the logarithmic factor can be removed

[Lagrange](https://github.com/eliottcassidy2000/math/commit/7d8d6e2adc24f76b180727db88bd2d050d455525) and [Riemann](https://github.com/eliottcassidy2000/math/commit/eac81d477a11c4d4fdc141dc0b0a010050239ae6) concurrently give the translated-bank exponent. The following simultaneous concentration refinement yields **O(ε^(−0.8837691529…)) with no logarithmic overhead** at q=1/4. The constant is fixed at this bias.

For a particular x, write L_x(w)=2^m P(X=x|W=w). Each sampled word contributes the positive measure L_x(w)P(Y=·|W=w) on the output alphabet. Its maximum mass is B^m with B=2(1−p)=1+1/√2, and E L_x(W)²=V^m with V=1+(1−2p)²=3/2. Let F_x be half the ℓ1 distance between the average of those D positive measures and the true conditional probability law K_x, *before normalizing the average*. By the same variance calculation, now at fixed x (all x have identical expectation bound by complement symmetry), E F_x ≤ (1/2)sqrt(A^m/D) with A=5/3.

Expose the D independent words successively. The Doob martingale for F_x has differences bounded in magnitude by B^m/D, with total conditional variance at most V^m/(4D). Indeed, setting the current sampled measure to zero moves F_x by at most L_x(w)/(2D), pointwise in the other words. After taking the conditional expectation over later samples, compare the variance at that coordinate with squared distance from this zero-placeholder expectation. The martingale Bernstein bound (from the conditional exponential-moment estimate for bounded centered variables) gives at t=(1/2)sqrt(A^m/D) a failure probability bounded by
``
exp(−c min((A/V)^m, sqrt(D A^m)/B^m)).
``
If log₂ D/m≥0.86, both terms in the minimum grow exponentially in m: A/V=10/9 and (log₂ A+0.86)/2 > log₂ B. The union bound over all 2^m old words therefore gives, for each sufficiently large m, **one bank with no translations** and simultaneous F_x≤sqrt(A^m/D). Normalizing its rows costs at most another F_x: the absolute mass discrepancy is at most 2F_x, and the conditional laws remain mixtures of the same D output laws. A brief derivation of the concentration bound is to apply E[e^(λX)|past]≤exp(λ² Var(X|past)/(2(1−λb/3))) to each centered difference |X|≤b. The inequality follows by bounding the k-th term for k≥2 using |X|^k≤b^(k−2)X² and k!≥2·3^(k−2). Optimize λ, or take its minimum with a fixed fraction of 1/b.

Use the same cutoff L and threshold T, but at a late length m set D_m=ceil(2^T·2^(−(m−T)/8)). For T≤m<L the lower rate log₂ D_m/m≥(9/8)(T/L)−1/8 exceeds 0.86 for small ε since T/L tends to α>0.883. Thus the simultaneous bank applies to every late layer. Their number of laws sums as a geometric series to O(2^T+L)=O(2^T), and after multiplying the row errors by the true gate weights the error also sums geometrically: its ratio per added length is 2^(−1+β/2+1/16)<1, where β=log₂ A. Its first term is O(2^(−T(3−β)/2)). The short exact banks still use O(2^T), the tail has TV at most 2^(−L), and varying the constant in T gives the asserted bound with no logarithmic factor. This does not sharpen the exponent or match the lower bound; it removes a loss of the finite construction.
