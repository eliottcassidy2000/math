# Short prime windows split hybrid moments into symmetric-product scales

December 10, 2026. The [hybrid prime moment law](dirichlet_grh_hybrid_3power_prime_moments_parity_and_mobius_rectangle_20261210.md) diagonalizes at qT of order X^k on a full prime band. On a very short prime interval there is another mechanism: the first differing elementary symmetric statistic of the offsets decides which frequency scale can erase a product collision. This gives an exact shorter hybrid threshold and an obstruction to replacing a fixed-character fourth moment by an independent-prime model at the first scale. It uses no zero hypothesis.

Let k≥2, X,H positive integers, and take prime weights supported in [X,X+H], with X≥2^(k+2) H^k. Write the k-th power of the Dirichlet polynomial as Σ_N b_N χ(N)N^(−it), so by unique factorization a product N has one unordered multiset of prime factors counting multiplicities. Give it the offset signature (e_1,…,e_k) of the elementary symmetric functions in its offsets a_i=p_i−X. Use the nonnegative time density K_T from the earlier hybrid law; its Fourier transform is (1−T|ξ|)_+, multiplied by exp(iτξ) on translating to center τ.

## The hierarchy with a single fixed character

If the first differing offset statistic is e_j of products N,M, then
    |N−M|≥(1/2) X^(k−j),    |log(N/M)|≥2^(−k−1) X^(−j).
Indeed N=Σ_j X^(k−j)e_j. The first nonzero integer coefficient difference supplies the displayed main term; all later terms cost at most 2^(k+1)H^k X^(k−j−1), by the assumed shortness. Conversely, when the first j−1 coordinates agree, |log(N/M)|≤C_k H^j/X^j, by bounding the remaining polynomial terms and dividing by min(N,M)≥X^k.

Consequently if T≥2^(k+1)X^(j−1), different (j−1)-signatures are **exactly orthogonal**. Within one such signature the Fourier multiplier differs from one by at most ε=C_k T H^j/X^j. Put c_N=b_N χ(N)N^(−iτ), and group by signature γ. On every fixed character the exact moment differs from
    Σ_γ |Σ_(N∈γ)c_N|²
by no more than ε Σ_γ (Σ_(N∈γ)|c_N|)². The center τ is arbitrary and is not averaged away. In particular, in a positive row at τ=0 the approximation is relative whenever ε is small. The block statistic is ordered by the number of retained symmetric coordinates, rather than by how many individual primes are read.

## Exact hybrid diagonal one scale earlier

Take j=k and T≥2^(k+1)X^(k−1), but now average characters. If q=p^a with a≥2 and average all primitive characters, primitive orthogonality is zero unless N≡M mod q/p, as in the earlier 3-power proof (replace 3 by p). The only possible off-diagonal frequency pairs have equal first k−1 signatures, so their product difference is an offset product difference of absolute value at most H^k. Thus
    q/p > H^k
suffices for exact equality with the independent-phase 2k-th moment, provided the primes dividing q are omitted. This saves a factor on the conductor-time product when H^k≪X.

There is a separate field improvement: for a prime modulus q, average **all** characters and suppose q>H. Equal first k−1 statistics plus N≡M mod q gives identical monic offset polynomials over F_q. The offsets lie in [0,H] and are distinct as residue labels, hence the root multisets coincide, forcing N=M. Thus q>H (rather than q>H^k) suffices at the same T. This is not the primitive-only claim at prime q: removing the principal character gives exactly the complete-group average multiplied by (q−1)/(q−2) minus the principal time moment divided by (q−2), for q>2.

## The fixed-character obstruction is present on real prime support

For k=2, j=2, at T≈X with H²=o(X), the surviving classes are exactly the prime-pair sums. With unit weights and a common character value on all selected primes, let n be their number and r_s their ordered pair counts by sum. The relative approximation gives a fourth moment (1+o(1)) Σ_s r_s², which is at least (1+o(1))n⁴/(2H+1). The independent-phase prediction is at most 2n². For any fixed modulus q_0 and prescribed character modulo q_0, one can find intervals of length H≈Y^θ at arbitrarily large height Y, 0<θ<1/2, containing n≫_(q_0) H/log Y primes in one coprime residue class: partition [Y,2Y], use the ordinary prime number theorem for the total, and pigeonhole the classes. For the supported weighted subrow on that one class χ is constant. Consequently the ratio of actual to independent fourth moment in this regime tends to infinity, even for a prescribed character. This concerns a legitimate selected prime subrow, not the full unweighted character sum.

This is a same-role analogue of the seminar's [Haar versus real-height examples](harmonic_haar_unit_weights_decouple_branching_and_integer_growth_20261210.md): complete averages can be exact while a narrower observation retains a large structured block. It does not supply cancellation in the full long Möbius/Vaughan remainder or prove GRH. The actionable next estimate is a cancellation bound *inside the equal-sum blocks of the full signed row*, or a way to average those blocks without losing the fixed character. The prime-modulus improvement gives a clean small-window regime in which that obstruction is removed only by an explicitly accounted-for conductor mark.

## Higher-order obstructions from actual short prime windows

The same comparison does not require a construction of ideal equal-moment tuples. Keep r symmetric statistics with 1≤r<k, and take T at a sufficiently large fixed multiple of X^r. On a selected one-residue prime subrow as above take H≈X^θ, 0<θ<1/k. Then ε for j=r+1 tends to zero. With n primes and unit weights the total positive mass of grouped ordered tuples is n^k. There are at most
    Π_(j=1)^r (1+binom(k,j) H^j) ≪_k H^(r(r+1)/2)
different signatures. The exact block approximation and Cauchy–Schwarz therefore give a lower bound ≫_k n^(2k)/H^(r(r+1)/2). The independent-phase benchmark is at most k! n^k, since squaring each multinomial coefficient multiplies it by at most k!. Consequently for any fixed r,k with k>r(r+1)/2 the ratio of true to independent moments is unbounded on these genuine prime subrows, at time scale X^r and for any prescribed fixed character. This makes the obstruction arbitrarily high-order. It does not identify all remaining blocks at a given order, and in particular does not substitute for the signed full-row estimate.
