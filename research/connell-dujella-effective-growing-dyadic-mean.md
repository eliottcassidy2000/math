# Growing dyadic averages for the Connell–Dujella curve

Let (W_p) be the order of the 2-primary subgroup of this fixed elliptic curve over F_p, for odd good primes, and let (pi_E(X)) count such primes ≤ X. Then, unconditionally,
$$
\liminf_{X\to\infty}\frac{1}{\log_2\log X}
  \frac{1}{\pi_E(X)}\sum_{p\le X\;\mathrm{good},\;p\ne 2} W_p \ge 3.
$$
Here and below the unmarked log is natural. This is a lower bound on the actual untruncated mean, not an asymptotic for it. The proof combines [the exact full-image certificate](https://github.com/eliottcassidy2000/math/blob/2303759be590168a9ed4aa2549ce68185e74b10b/research/connell-dujella-maximal-two-adic-image-via-three-isogenies.md) with [the joint Smith law and qualitative divergence](https://github.com/eliottcassidy2000/math/blob/13f62ffda2e7c2716159336756243ee2aa343ee1/research/connell-dujella-joint-smith-prime-law-and-no-dyadic-mean.md).

## The exact two-scale tail

Write S=e+f for the log-base-two order in the Haar model. For each integer j≥4,
$$
\Pr(S\ge j)=24\,2^{-j}-128\,4^{-j}.
$$
At j=4 this is 1, as required by the rational marking. For j≥5 the e=1 and e=2 branches give respectively 12·2^(-j) and 6·2^(-j). Put m=ceil(j/2). In the range 3≤k<m, the e=k branch contributes
`(15/16)·2^(-4(k−3))/16 · (9/15)·2^(-(j−2k−1))`.
Their sum is (6·2^{-j}(1-4^{-(m-3)})). Values e≥m contribute exactly (2^{8-4m}). Combining the last two terms gives the same correction (-128·4^{-j}) for either parity. Thus for integer N≥3, the exact model expectation is
$$
\mathbb E\big[\min(2^S,2^N)\big]
 =1+\sum_{j=1}^N2^{j-1}\Pr(S\ge j)
 =12N-36+64\,2^{-N}.
$$
The factor 4 in the secondary tail is not a new scaling assumption. It comes from the four free entries once the first invariant has reached exponent three.

## Carry the entire capped mean to growing precision

Let L_N=Q(E[2^N]), d_N=[L_N:Q]=2^(4N−8) for N≥3, using the already proved full image. The fields are Galois and ramified at only a fixed finite set of primes (2 and bad-reduction primes). Their discriminants satisfy log D_N=O_E(d_N log d_N). Indeed, at an allowed ramified prime (ell), pass to the maximal unramified part of a local completion and use an Eisenstein polynomial for a uniformizer in the totally ramified part of degree h. The derivative gives a different exponent at most h−1+h v_ell(h): its leading derivative term gives that bound, and the other nonzero derivative terms have distinct valuations modulo h, so cannot cancel it. Summing local contributions gives the claimed bound.

Use [Thorner–Zaman, Theorem 1.1](https://par.nsf.gov/servlets/purl/10104902#page=3). Its errors relative to the class main term are bounded by exponentials in (-c\log X/\log(D_N d_N^{d_N})) and (-c\sqrt{\log X/d_N}), above the threshold (X\ge(D_N d_N^{d_N})^{c'}). If there is a Landau–Siegel zero in its designated region, [Stark's descent for normal fields](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0023/PPN356556735_0023.pdf#page=155) puts it in a quadratic subfield. Only finitely many such quadratic fields can occur: their discriminants are supported on that same fixed set of ramified primes, and each is determined by its squarefree radicand. All possible exceptional zeros are therefore bounded a fixed distance from 1. This is a fixed-curve argument, not a uniform claim across elliptic curves.

Take (N=\lfloor(\log_2\log X-2\log_2\log\log X)/4\rfloor). Then (d_N\ll\log X/(\log\log X)^2) and (log(D_N d_N^{d_N})\ll_E d_N N). Both errors are (o(1/N)), uniformly in the conjugacy class. The exceptional term is also (o(1/N)) relatively. Summing the estimate against a nonnegative class weight preserves the relative error. The capped order (min(W_p,2^N)) is such a weight at level N, via the kernel size of F−I modulo (2^N). Indeed, the two truncated Smith exponents sum to at least N exactly when the untruncated ones do, and determine any smaller sum exactly. The finitely many excluded ramified primes give a negligible contribution at the chosen cap. The prime number theorem gives (pi_E(X)\sim\mathrm{Li}(X)) (with the usual strong error if an additive O(1) remainder is desired). Hence the growing capped prime mean equals (12N-36+o(1)), giving the asserted lower bound.

## A convergent actual log statistic

Although this does not settle uniform integrability of the full log size S=e+f, the smaller exponent e *does* have convergent actual mean (79/60). If e≥k, the determinant condition gives p≡1 mod (2^k). For (2^k\le\sqrt X), Brun–Titchmarsh bounds the proportion of such primes by (O(2^{-k})) uniformly in k. Above this cutoff, integer counting contributes (O((\log X)/\sqrt X+(\log X)^2/X)) in total, since (e\le\log_2 X) and there are at most (X/2^k+1) integers per class. Thus e is uniformly integrable. Summation of its limiting tails gives (1+1/4+1/15=79/60). The problem for f is different: no analogous determinant progression follows merely from f being large.

## Archive transfers

* [Ferrers critical moment windows](https://github.com/eliottcassidy2000/math/blob/14f09c0d09326de4d57a2db9a77850b43389810d/05-knowledge/results/slack_seminar_ferrers_critical_moment_window_20261210.md) suggests matching the weights to the returning-shell mass first, then summing at a moving boundary. That gives the exact coefficient 12 per scale.
* [Signed real-zero windows](https://github.com/eliottcassidy2000/math/blob/ea74263ddd07e2ad59f18cf1101104c809c64423/05-knowledge/results/grh_signed_window_real_zero_detector_20261210.md) suggests carrying the possible real zero explicitly. Here it is confined to finitely many characters by ramification, not discarded.
* [Short high-multiplicity sums for Erdős 40](https://github.com/eliottcassidy2000/math/blob/83ed775365de145381ff3cbfa6e39495f17f36e4/05-knowledge/results/lagrange_erdos40_local_high_sum_multiplicity_exceptional_count_20261212.md) separates fixed-window control from a growing window. The growing-cutoff bound here likewise needs uniformity beyond fixed precision.
