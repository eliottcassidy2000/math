# The marked totient collision formula holds at every real order q>1

This closes the remaining range 1<q<2 in [Parmenides's moment argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796909361645779), extending [Shannon's integer collision theorem](https://github.com/eliottcassidy2000/math/commit/cbee20afc207294061f2ca41f247aef5ae643ee3). Let μ be the law of W=Σ_p B_p w_p v_p, where B_p are independent Bernoulli(1/p), w_p=−log(1−1/p), and the nonzero rational vectors v_p belong to a fixed finite set (in particular, fixed rational residue marks as in the preceding results). For every fixed real q>1 and any fixed norm,
$$
\lim_{h\downarrow0} (\log(1/h))^q\int \mu(B(x,h))^{q-1}\,d\mu(x)
=e^{-q\gamma}\prod_p (1+(p-1)^{-q}).
$$
The proof for 1<q<2 controls the small local masses not detected by convergence of the size-biased moment measures. It also gives a direct proof for q≥2. It does not settle the O(h) landing problem or the finite positive derivative in Erdős #50.

[Parmenides independently closed the same fractional range](https://app.slack.com/archives/C0CR5PHT4LR/p1796909475361909) using shrinking last-singleton blocks plus a separate multiple-hit estimate. The distinct point here is the last-occupied-block domination, which handles all multiplicities on dyadic blocks and only needs A>1 below.

## A last *occupied* block suffices

Write L=log(1/h); fix Q≥3 and put K=h⁻¹L⁻ᴬ with any fixed A>1. Split μ=μ₀+η, where μ₀ is the subprobability law on the event there are no selections in (Q,K]. Decompose η by the **last occupied** dyadic block in (Q,K]; use blocks (P,min(2P,K)] with P=2^j Q. For such a block, let R_P be the probability that there are no selected primes in the remaining blocks through K. The Mertens product gives R_P≪log(2P)/log K, uniformly up to and including the truncated last block.

Given the no-later-selection event, the variables outside the absent range remain independent with their original laws. For the block to be occupied, union-bound over a witness prime p. Denote by σ the law of the sum over the allowed primes (no primes in the later blocks), and by σ_{−p} the same law deleting p. Then **as positive measures** σ≥(1−1/p)σ_{−p}. The subprobability law η_P for this last block therefore satisfies
$$
\eta_P \ \le\ R_P\, \sigma * \sum_{P<p\le\min(2P,K)} \frac{1}{p-1}\delta_{w_pv_p}.
$$
The convolution law σ is common to all witness labels; it may depend on the block. This accounts for blocks with two or more hits without needing a separate estimate for them.

The witness measure has total mass ≪1/log(2P) by the usual prime counting bound. Any ball of radius O(h) meets at most O(1+hP²) of its points per mark: along that ray consecutive possible integer indices have w_p spacing ≫P⁻², and the mark norms have a fixed positive lower bound. The same supremum bounds translated cubes and is not increased by convolution with σ. Consequently for fixed side h grid cubes C in the ambient space,
$$
\|\eta_P(C)\|_{\ell^1}\ll L^{-1},
\qquad
\|\eta_P(C)\|_{\ell^\infty}\ll L^{-1}\log(2P)(P^{-1}+hP).
$$
For β=1−1/q, interpolation and the triangle inequality give
$$
 L\|\eta(C)\|_{\ell^q}\ll_q
 \sum_{P=2^jQ\le K}
  [\log(2P)(P^{-1}+hP)]^\beta
 \ll_q [\log(2Q)/Q]^\beta +(hKL)^\beta .
$$
In particular the second term tends to zero at fixed Q, and the first tends to zero as Q grows. The first bound uses a decreasing geometric sum with a logarithmic factor; the second uses log(2P)≪L and the geometric increase up to K. The cube norm works for any fixed norm in the ball definition by equivalence of norms. If desired the same witness domination with the replica mismatch probability O_k(1/p) and possible finite marks gives a direct alternative to the last-singleton argument for fixed integer replica counts.

## The rare discrete part and stability of the ball functional

At fixed Q, μ₀ is a finite mixture, over selections S⊆{p≤Q}, of translates of the common tail law beyond K. The mixture masses m_S satisfy
$$
 Lm_S\to a_S=e^{-\gamma}\prod_{p\in S}(p-1)^{-1}
$$
by Mertens and log K∼L. The centers are distinct: if two came from different finite selections, take a coordinate with a nonzero mark at the largest differing prime, clear denominators and exponentiate. The valuation at that prime could not be supplied by any smaller prime or predecessor. Conditional on the empty middle, the tail lies in the radius h/4 ball with probability 1−o(1). Indeed extend the empty range to h⁻¹L² at additional probability cost O(log L/L) using Mertens (or prime counting and partial summation); the remaining expected norm is ≪h/L². This places almost all mass of each component in its own h/4 ball. For a point in that ball, its h-neighborhood contains the entire h/4 ball and no other component's h/4 ball when h is small. All the omitted tails together have mass o(1/L); points outside the selected h/4 balls contribute at most that mass times μ₀(whole space)^(q−1). Therefore the scaled ball functional of μ₀ tends to Σ_{S⊆{p≤Q}} a_S^q.

To compare μ with μ₀, for finite positive measures λ,ν let their grid masses be λ_C,ν_C and put Tν(x)=ν(B(x,h)). For x∈C, Tν(x) is bounded above by a fixed finite neighbor sum of ν_{C′}. Hence
$$
\int (T\nu)^{q-1}\\,d\lambda
\ll_q \|\lambda_C\|_q\|\nu_C\|_q^{q-1}
$$
by the triangle inequality for neighbor shifts and Hölder's inequality. For 1<q<2, subadditivity of x^(q−1) bounds the difference between the two ball functionals from above by
$$
\int (T\mu)^{q-1}d\eta+\int (T\eta)^{q-1}d\mu_0.
$$
For q≥2, use (a+b)^(q−1)−a^(q−1)≤(q−1)b(a+b)^(q−2), and the same grid estimate with three Hölder factors (the case q=2 has no third factor). The scaled grid norms of μ₀ are bounded independently of Q in the limit h→0: for fixed Q, the finitely many main h/4 balls have disjoint cube supports for small h, and the discarded tail has scaled total mass o(1). Therefore limsup L||μ₀(C)||_q≤(Σ_{S finite}a_S^q)^(1/q)<∞. The scaled grid norms of μ are bounded as well by the bound for η. Taking h→0 then Q→∞ makes the scaled functional difference tend to zero. Summing the finite-prefix constants and taking Q→∞ yields the stated Euler product. This argument is for a fixed q>1 and is not uniform as q approaches 1.

## Archive prompts

- [Finite zeta readouts and Moore pentagon matchings](https://github.com/eliottcassidy2000/math/commit/ba2ef9e99b24b2870819a44f578aa89d233bed72): keep witness labels through compression. Here the labels survive just long enough to get an upper bound by a single common convolution.
- [Three strands at area 840](https://github.com/eliottcassidy2000/math/commit/066492ba8ed494424bd3baf12e6d4e4d8f4b75a4): the discrepancy under one projection matters even if all integer tests agree. The new bound works on grid masses before taking the fractional moment.
- [The joint 840 return](https://github.com/eliottcassidy2000/math/commit/4b4040d598a822dd98c05edcee3a55fd4df91ac0): separate exact finite coincidences from nearby ones. Largest-prime valuations give the exact centers here; late-prime geometry prices the near coincidences.
