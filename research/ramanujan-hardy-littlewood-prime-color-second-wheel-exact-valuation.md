# The prime-color second wheel has an exact imbalance criterion and valuation

This extends the [three-color second-wheel result](https://github.com/eliottcassidy2000/math/blob/7b5e7225e3a9010c3b205624815a29789ee98eb3/research/hardy-ternary-histogram-second-wheel-exact-obstruction.md). Let p be odd, b≡1 mod p, and permute a fixed upper digit histogram of length pR above an arbitrary fixed suffix. Let a_i count digits of color i modulo p, for 0≤i<p. The p lifts of the fixed residue mod b−1 into mod p(b−1) are exactly balanced **iff Σ i a_i is nonzero modulo p**.

More precisely, index the lifts by W=Σ_j j·digit_j mod p, translating to account for the suffix and using the color-word counts (every color word has the same number of fine histogram lifts). Multiplying position labels by any nonzero scalar mod p permutes the positions, so the nonzero W classes all have a common count N_*. Put C=N_0−N_*. In the zero-sum case write a_i=pA_i+r_i, 0≤r_i<p, and J=Σ r_i/p. Then
     
    v_p(C)=J+v_p(R!)−Σ v_p(A_i!),
    C / (p^J R!/Π A_i!) ≡ (−1)^J / Π r_i!  (mod p).
     
The expression compares integer carrier counts only. It does not assert which of the allowed starts are primes.

## The small group determinant

Since b^j≡1+j(b−1) mod p(b−1), C is the coefficient x^a in P^R, where P is the cyclic group determinant
     
    P(x)=Π_(j=0,…,p−1) Σ_(i=0,…,p−1) ζ^(ji)x_i.
     
The support lies in weighted degree 0 mod p, so a nonzero weighted sum gives balance immediately. Write P=Σ x_i^p+pU with integral U: modulo p the cyclic shift matrix is unipotent, so the determinant reduces to (Σx_i)^p. The pure coefficients are 1 for odd p. For a nonpure exponent vector e of total p and weighted sum zero,
     
    [x^e]U ≡ −1/Π e_i!  (mod p).
     
To see this, rotate the colors so e_0>0 (the odd-prime determinant is invariant under this rotation). Divide by x_0^p and take the formal logarithm in the other variables. For their total degree l=p−e_0<p, the logarithm coefficient is p(−1)^(l−1)(l−1)!/Π_(i>0)e_i!, by the trace of the l-th power of the cyclic shift combination. Through degree l every log coefficient is divisible by p and the exponential terms involving two or more logs are divisible by p² (all factorial denominators there are units). Multiplying by e_0! and using Wilson gives the stated congruence. [Thomas's circulant support theorem](https://arxiv.org/abs/math/0301048) concerns the nonzero monomials of a single determinant; here the valuation of its arbitrary R-th power is what prices the wheel.

## Count labeled zero-sum packets

For pJ labeled colors with total sum zero mod p, the number of zero-sum subsets of size p is congruent to J mod p. Indeed the indicator of zero is 1−x^(p−1). Expand the sum of the (p−1)-st powers of subset sums. A monomial involving j distinct labels has 1≤j≤p−1, and its number of completions is binomial(pJ−j,p−j)≡1 mod p by Lucas, so the power-sum contribution equals the (p−1)-st power of the full sum, namely zero. The constant indicator term gives binomial(pJ,p)≡J. Remove a zero-sum packet and repeat. By induction the number of **ordered** zero-sum packet partitions is J! mod p. Therefore, for the residual multiplicities r_i, the coefficient of x^r in U^J is congruent to (−1)^J J!/Π r_i!, by converting labeled partitions back to ordered color packets. Pure packets cannot appear because r_i<p.

## Higher terms cannot cancel

In the expansion of P^R, using j mixed factors requires j≥J since the pure powers can contribute only exponents pB_i with B_i≤A_i. At j=J one must take B_i=A_i, giving exactly the stated leading unit after dividing by p^J R!/Π A_i!. Terms with j>J, normalized instead by R!/Π A_i!, have valuations at least j−v_p(j!), from their factor p^j, the j! denominator, and integer falling factorials A_i!/B_i!. Since J≤p−1 and p is odd, this is >J except possibly j=p and J=p−1. In that case the required coefficient of U^p has at least one exponent nondivisible by p and hence is divisible by p by Frobenius, closing the exception. Thus the first packet contribution cannot cancel. For p=3 the weighted-zero criterion is exactly that all three counts agree mod 3. For p=5 it can be met without all five counts agreeing; e.g. (3,1,0,0,1) already has a nonzero imbalance of valuation one. A fixed suffix shifts the named residues but does not alter the criterion.

Direct checks using signed permutation expansion of P and exact powers verified the valuation for 368 compatible histograms at p=3,R≤8, 3,129 at p=5,R≤4, and 5,784 at p=7,R≤2. The [archived radix–tournament orbit dictionary](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md) is a useful comparison: keep the cyclic orbit marks before collapsing them to a count. Here it is the sum of the residual packet labels that makes the prime-wheel dichotomy exact. This supplies no estimate for the prime-weighted Hardy–Littlewood pool.

AI-assisted research.
