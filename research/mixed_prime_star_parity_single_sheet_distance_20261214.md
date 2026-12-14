# A single-sheet change has a delayed and sometimes fragile parity signature

Starting from the [one-bit star inverse](https://github.com/eliottcassidy2000/math/blob/9f181cc3814f47ba96260329f5fc5e44f4161109/research/mixed_prime_sheet_bank_inverse_from_star_denominator_parity_20261214.md), we compute the exact first read which distinguishes two same-rank banks differing at one visible position. This is a readout theorem for the controlled star, not for general mixed-prime discrepancies.

Let t≥2 and let p₁<⋯<p_t be the ordered sheet bank. Compare two banks having the same first j−1 primes and the same primes from positions j+1 through t−1, with a<b the alternative primes at position j<t. The final prime may change freely as long as the order is preserved, since it does not affect the parity curve. Put P(X)=∏_(i<j)(1+X^pᵢ) and let Q_tail be the inverse note's prefix-product sum for positions j+1 to t, of rank t−j; it does not use position t either.

**Exact first distinction.** At integer centers c≥0 the two flags first differ at
     
    c = a+1               if t−j is odd,
    c = a+p_(j+1)+1       if t−j is even.

The second case involves a visible next prime (j+1≤t−1). In particular the earlier exact-magnitude breakpoint at a+1 can disappear completely from the parity prefix. For example, {3,11,19} and {5,11,17} have equal sums and their flags first differ at center 15, not 4.

## Generating function and first nonzero term

Let f(c) be the full-denominator bit and let h_w be the residual-height counts with the extra zero term for the empty subset. Over F₂,
     
    f(c) = Σ_w h_w (c−w)_+  (mod 2),
    Σ_(c≥0) f(c) X^c = X(1+X)^(-2) Σ_w h_w X^w.

Indeed the parity ramp begins 0,1,0,1 at c−w=0,1,2,3. Also Σh_w X^w=1+Q_bank. In the prefix-product expression for Q_bank, all summands stopping before j cancel in the comparison. Factor the rest to get the full difference curve
     
    Δf(X) = X P(X) (X^a+X^b) Q_tail(X) / (1+X)^2                  in F₂[[X]].

Both P and the reciprocal factor have constant term one. The first term of (X^a+X^b) has degree a. If the tail has odd rank its Q has constant term one. If it has even rank its constant term vanishes, and the lowest surviving positive exponent is its smallest prime: it appears in one term for each prefix containing that prime, an odd number. No smaller positive exponent is attainable. This proves the two cutoffs. For the displayed rank-three example, the difference series simplifies exactly to X^15.

## Sharp loss from one missing bit

If j=t−1 and b=a+2 (both odd), Q_tail=1 and X^a+X^b=X^a(1+X)^2. Hence
     
    Δf(X) = X^(a+1) ∏_(i<j)(1+X^pᵢ).

The distinct differing centers are exactly a+1 plus the subset sums of earlier sheets with *odd* representation multiplicity. Coincident subset sums cancel, so this is also an exact Hamming distance formula.

The rank-two example {3,13} versus {5,11} has the same exact zero-center reading 16 and differs at **only center 4**. Thus even with the rank, the exact zero-center cost, and every other bit supplied, one known erasure can make recovery impossible. At rank three, {2,3,13} versus {2,5,11} has equal zero-center reading 18 and differs at exactly centers 4 and 6. A single wrong bit can put a received curve at distance one from both banks. These are limitations of the parity observable, not of the [adaptive exact-cost read](https://github.com/eliottcassidy2000/math/blob/d378baf96b72258a1402dda1eb0a2a18b4d323/research/mixed_prime_star_curve_adaptive_noisy_prefix_inverse_20261214.md).

Transfer: the archive's [Thue–Morse contact cubes](https://github.com/eliottcassidy2000/math/blob/1dd2092aa2f58e195ac782e3707a20699fcf5e5f/05-knowledge/results/moore57_quadratic_tensors_20261125/THUE-MORSE-TRADE-CUBES.md) track signed hypercube contacts. Here the cube becomes literal in the parity polynomial after a two-step change cancels the ramp; only its modulo-two projection survives, so collisions erase coordinates rather than create additional witnesses.
