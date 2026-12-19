# Large deviations of the growing-width 367/935 conversion factor

The concurrent [Gaussian overlap laws](./erdos-powerful-block-growing-width-typical-gaussian-seam.md) describe fluctuations at √(k log k). The natural scale for a large displacement is k, with exponential speed k/log k rather than k.

Let Z_k=(log R_k−E log R_k)/k for starts uniform modulo W_k=∏_{p<k}p². Put r(x)={1/x}, w(x)=1 on 0<x≤1/2 and 2 on 1/2<x≤1. Define

    Λ(t)=∫_0^1 [log(1−r(x)+r(x) exp(t w(x))) − t w(x) r(x)] dx.

Then Z_k obeys the full large deviation principle with speed k/log k and good convex rate I(z)=sup_t (tz−Λ(t)). In particular an open interval strictly inside the possible displacement range has probability exp(−(inf I+o(1))k/log k). No assertion is made about a single extremizing residue or about the absolute powerful-part product.

Proof: write v_k=k/log k and expand log E exp(t v_k Z_k) as a sum over independent prime registers. Each summand for p is the log moment generating function of the centered exponent at argument t log p/log k. The exponent range is at most two. For p≥εk, the p² collision has probability O_ε(1/k) and changes this log moment by O_(ε,t)(1/k), including the centering. Uniformly on that prime range log p/log k→1. The remaining register is a centered Bernoulli of parameter frac(k/p), multiplied by w(p/k); the factor two is specifically the one-hit versus two-hit jump above k/2. Prime number theorem Riemann sums show that after dividing by v_k this part tends to the stated integral from ε to 1. The omitted prime contribution is O_t(ε): the bounded summands times the number of primes below εk divided by v_k. Let ε→0.

The function Λ is finite and differentiable for all real t by dominated differentiation, and the centered variables Z_k live in a fixed bounded interval for all large k by the range bound and ∑_{p<k}log p=O(k). Hence Gärtner–Ellis gives the full LDP, including the usual open and closed set statements. Its variance curvature Λ''(0)=8 log 2−4−log π agrees with the independent Gaussian calculations. Its top endpoint is ∫ w(x)(1−r(x)) dx = γ+1−log 2, the exact leading gap from the mean to the maximum. Indeed ∫ r(x) dx=1−γ by summing over intervals (1/(j+1),1/j], and ∫_(1/2)^1 r(x)dx=log 2−1/2.

Actual starts on [X,X+H] satisfy the same LDP whenever log(H/W_k)/(k/log k)→∞. The total variation residue discrepancy ≤W_k/H is then superexponentially small on this scale, so upper and lower exponential bounds transfer. For H=X this includes k≤(1/2−ε)log X by the prime number theorem. That is stronger than ordinary fixed-distribution convergence, but does not say a maximum is representative.

Archive transfers: marked CRT wheel addresses preserve the joint cumulant, large deviations distinguish the far tail from the Gaussian scale as in the cap-two Gilbreath run law, and the growing-width budget comes from counting full residue laps rather than treating every observed shift as independent.