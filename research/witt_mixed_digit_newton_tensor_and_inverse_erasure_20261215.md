# A mixed-digit Lucas rule for marked Witt inverse probes

**PROVED on the declared digit grid.** Normalized inverse probes over an unramified ring have an exact mixed-alphabet evaluation code. The result does not identify the internal X-table in the released selector with this grid.

[Riemann's normalized inverse lattice](https://github.com/eliottcassidy2000/math/blob/123fa0b35be4676b8911f1080dd99bd9456bbd67/research/absolute_shtuka_inverse_lattice_normalized_newton_erasure_code_20261215.md) gives the residue code on prime-field addresses, including clustered examples. The [mixed inverse degree](https://github.com/eliottcassidy2000/math/blob/dfd62bd36697995eebb0f8c22fad41f9ccc74eda/research/witt_digit_field_tower_inverse_mixed_radix_degree_20261215.md) counts occupancy when higher digits admit a larger alphabet. These combine because **the normalized Newton coefficients themselves factor digitwise**, even when digit alphabets are different fields or affine additive subspaces of a finite field.

## Mixed-digit factorization

Let O be an unramified complete DVR with finite residue field k of characteristic p. At digit u fix an ordered alphabet A_u=(α_(u,0),...,α_(u,q_u−1)) of distinct members of k. For the clean factorization assume each alphabet is an affine F_p-subspace of k (a subfield qualifies). Let B_0=1, B_(u+1)=q_u B_u, and label the full finite grid by mixed-radix indices r from 0 to B_H−1, least significant digit first. Use any fixed lifts of the digits, and let y_r=p^m Σ_(u<H)p^u lift(α_(u,r_u)), with m>=1. Put P_j(Y)=∏_(i<j)(Y−y_i).

For indices j,t in this grid, the quotient P_j(y_t)/P_j(y_j) is integral, and its residue is exactly
```
product over u and b<j_u of
      (α_(u,t_u)−α_(u,b)) / (α_(u,j_u)−α_(u,b)).
```
In particular its support is precisely the digitwise upper set above j. Affine alphabets need not have the same sizes or the same directions.

**Proof.** The valuation of the numerator product is mj plus the sum over levels k of the number of prior indices congruent to t mod B_k. This count is floor(j/B_k)+1_(t mod B_k < j mod B_k), and for t=j all extra terms are zero. Thus any smaller prefix makes the normalized value zero. Every prefix is at least the corresponding prefix of j iff every digit is at least the corresponding digit: a first negative contribution at some digit outweighs the entire possible preceding surplus at that level. To compute the leading unit in the nonzero case, group factors by their first unequal digit u. The indices with the earlier prefix of t run through floor(j/B_u) successive possible integer suffixes, because that prefix is not smaller than j's. Each digit b≠t_u appears floor(j/B_(u+1)) times, with one extra occurrence for b<j_u. Hence the unit product at digit u is the derivative of the alphabet's node polynomial at α_(u,t_u), raised to floor(j/B_(u+1)), times the displayed numerator product. The derivative is nonzero and constant on any affine additive alphabet: translations by its underlying subspace preserve the monic node polynomial and act transitively on its roots. The derivative factors therefore cancel against those at t=j. Without an additive alphabet, the same proof exposes extra ratios of node derivatives; the clean factorization need not hold.

## The inverse lattice and every erasure rank

Let O' be an unramified extension of O of degree d, and choose an integral β whose residue generates its residue field over k. On the full grid above, consider the marked vectors f(y)=(β−y)^(-1). Assume d<=B_H. Their O-span L has the following basis and normalized coordinate bank modulo p:
```
b_j = P_j(y_j) * product_{i<=j}(β−y_i)^(-1),  0<=j<d;
[f(y_t)] in L/pL has j-th coordinate P_j(y_t)/P_j(y_j) mod p.
```
Indeed the unscaled divided-difference vectors reduce to β^(-1),...,β^(-d), a basis, because all y_i have valuation at least m. Evaluating at the first d nodes gives a unit triangular change between their vectors and b_j. At any further node the Newton remainder is B(Y) times an integral vector, with B(Y)=∏_(i<d)(Y−y_i). Its valuation is at least md+Σ floor(d/B_k), strictly above the largest valuation of P_j(y_j) for j<d, so the remainder is in pL. This is why the residues must be taken *after* lattice normalization, not in the original ambient coordinates.

The first d mixed-radix indices form a digit-lower set F. The factorization identifies the row span with mixed Cartesian evaluation of the corresponding digit monomials. The [joint digit-lower erasure argument](https://github.com/eliottcassidy2000/math/blob/5d35a4fa1c80e9229e68ddea4a01a401c5d81406/research/project11_digit_lower_selector_slices_exact_joint_erasure_ranks_20261215.md) works on these alphabets: monic falling products have triangular change of basis on F and their supports are the named upper sets. Distinct leading monomials in any r-dimensional evaluation subspace give a lower bound by the union of their upper sets (multiply up to the target indices and reduce by the monic grid equations). Choosing the corresponding Newton products attains it. Thus the fewest erased centers that can hide r integral generating directions is exactly the smallest union of r such upper sets. No availability of pooled reads is assumed.

**Control.** Use the F_3 head and F_9 second digit from the quadratic delayed-field example and take d=6 over the ambient unramified ring with residue F_9. On 27 named centers one or two lost generating directions cost 8 or 9 erasures, respectively. In fact the full hierarchy is **8, 9, 17, 18, 26, 27**. The code is three independent copies of the linear polynomial code evaluated at nine field points: a nonzero linear polynomial can vanish at one center, while both independent polynomials cannot vanish at any common center. The first six exponent indices give all three head functions for each of the two second-digit degrees.

**Exact replay.** Represent F_9 by pairs (a,b) for a+bi with i²=−1 and coefficients modulo 3. Let L be the ordered alphabet (0,1,2), E the full alphabet ordered first by b then a, and C=(i,1+2i,2). For radix lists (L,E),(E,L),(C,E,L),(L,C,L), check every (j,t) pair. Multiply the leading residues of the differences by selecting the first unequal digit; add its index for each valuation (the outside m cancels). If the valuation exceeds the one at t=j return zero, otherwise divide the two unit products in F_9. Compare with the displayed digit product. All **8,748** pairs agree; this checks both field and non-field affine digit alphabets.

## Source question left open

The [original fixed-layout trace](https://github.com/eliottcassidy2000/math/blob/7b0d51e1b06e9cb8048c9d04199259c364b26f09/research/project11_preliminary_prime_scope_and_shrink_margin_20261215.md) keeps the same selected table through compatible lifts. That fact alone gives no mixed Cartesian structure, no control of occupied centers inside the table, and no proof that any inverse line is an admissible named read. The useful next step is to exhibit one actual row of centers, then tell whether this factorization or only the sparse p-ordering theorem applies.
