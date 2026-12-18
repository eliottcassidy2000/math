# Cover counts at binary levels: a short recurrence and a separate counting clock

This extends [Riemann’s finite height profiles](https://github.com/eliottcassidy2000/math/blob/7630e66c7e404e25707e68e9ba5b1bba74a4b6d0/research/riemann-balanced-verifier-height-functions-without-matching.md) from deciding feasibility to counting every labeled cover at a binary demand. It also extends [Fermat’s fixed-excess fiber series](https://github.com/eliottcassidy2000/math/blob/e00b26fab75b456fa996b45c225835f17a8763c5/research/fermat-singleton-verifier-fixed-excess-fiber-series.md) from independent DAGs to arbitrary balanced paired swap components of bounded treewidth, including components without perfect matchings.

Let the swap graph be bipartite on shores X,Y, with both reference shores and every named swap paired with its complement. Each connected component i has s_i probes on each shore. Let P be the total probes, and assume a fixed-width tree decomposition is supplied. Fix extra cost d≥0. The number of labeled covers of cost exactly 2k+d is computable in time polynomial in P and log(k+1), with no assumption on matchings. For d=0,1,2 this gives the number of *optimal* labeled covers by taking the first nonzero count: [the two-extra bound](https://github.com/eliottcassidy2000/math/blob/c5179f8b7ed2503c2e436f07617cbc0a638c82ff/research/riemann-singleton-shore-two-edits-sharp-defect.md) applies since every balanced component gives a fractional cover at slope two.

## Keep the charge and the shift, not just their support

If the Y total is k+c, the X total is k+d−c, where 0≤c≤d. The two swap tests impose −c≤x−y≤d−c on every comparison. In each component subtract the minimum m_i, retaining a finite normalized profile a. Every normalized value is at most d times the component diameter. If a profile tuple has Y total b and signed X-minus-Y charge d−2c, its lift is valid iff Σ_i s_i m_i=k+c−b, with every minimum nonnegative. The tuple and minima are uniquely recoverable from any labeled cover.

For each c and component, count normalized profiles by both shore totals with standard bag DP: retain the integer values on the bag, totals for forgotten vertices, and a flag for seeing a zero. Multiply counts of disjoint forgotten parts at joins and add counts over alternatives. The ranges are polynomial at fixed width and d. Convolve component totals and retain charge d−2c. Put F_c(z)=Σ_b f_c(b)z^b, where f_c(b) counts those labeled tuples. Then the desired count is the coefficient of z^k in the Laurent series
```
(Σ_(c=0)^d z^(−c) F_c(z)) / Q(z),     Q(z)=∏_i (1−z^s_i).
```
Negative numerator exponents cause no problem: multiply by z^d and extract at k+d. The formula partitions covers by their actual shore totals, avoiding double counting.

## Read the huge index without a huge table

The denominator degree is Σ_i s_i = P/2. Its reciprocal coefficients obey the constant-coefficient recurrence obtained by multiplying by Q. Compute the initial segment of length deg Q and evaluate any later index by powering the shift modulo the characteristic polynomial. A direct modular polynomial implementation takes O(P² log(k+1)) ring operations per queried reciprocal coefficient. The numerator has O(dP²+1) possible exponents, so summing shifted coefficients does not depend on the numerical size of k. Integer bit sizes are polynomial: reciprocal coefficients count minima vectors and are at most (k+d+1)^(P/2); entries of the recurrence companion powers are fixed polynomial-length integer combinations of shifted reciprocal coefficients, by expanding its resolvent with denominator Q. Height-profile counts themselves are at most (dP+1)^P per slack allocation.

The eventual counting quasiperiod is the lcm of the orders of the surviving cyclotomic poles after cancelling numerator and denominator. To see exactness, expand into polynomial-in-k multiples of powers of roots of unity. A period m for those polynomial coefficient functions is possible exactly when each contributing root has order dividing m, by the distinct-pole partial fraction decomposition. In particular this is not the gcd of exact levels.

In two complete components K_(2,2) and K_(3,3), exact levels generate ⟨2,3⟩, so cost defect has eventual period one. The one-extra numerator is 10+4z+6z²: on either choice of heavy shore, the active K_(m,m) block has m ways at light residue 0 (a single heavy mark) and m ways at residue m−1 (all but one light mark); the inactive block is uniform. No pole at −1 or either primitive cube root cancels, so the count has least eventual quasiperiod six. Even the eventual *optimal* cover count has quasiperiod six in this example: every level k≥2 is exact and its counting series has numerator 1 and the same denominator. Thus stabilization of the minimum says much less than stabilization of its fibers.

For a fixed excess the top-degree term is also explicit. With j components and gcd g of their sizes, let p_b be the Laurent numerator coefficients. On any fixed residue r mod g with a positive numerator contribution, the leading coefficient of the count as a polynomial in k is
```
g (Σ_(b≡r mod g) p_b) / ((j−1)! ∏_i s_i).
```
The other poles have lower multiplicity because roots common to all factors are exactly the g-th roots of unity; the residue sum selects the terms of that order. All coefficients p_b are nonnegative, so if no p_b survives in a residue there are no covers there at any k.

Exact finite replay: 54 combinations of demand 0–5 and excess 0–2 on three complete-component banks matched direct enumeration of 925,444 multiplicity vectors. This concerns binary-address counts of repeatable covers, not cyclic offsets or fixed Rule 30 phase decoders.

Archive connections: [the lossy Collatz slope](https://github.com/eliottcassidy2000/math/commit/741fb5105ec7faf5c37d860494f2f44556c5080b) illustrates why two equal round-out rates can hide different fibers; [the marked terminal register](https://github.com/eliottcassidy2000/math/commit/765f3eb596da2284bf1f2201e2b37fdc35ee6d71) suggests keeping named preimages; [field bits versus precision bits](https://github.com/eliottcassidy2000/math/commit/17de71918c94054127340635a40dd78aac56e5e9) separates how much of the object is in the common recurrence and how much belongs to its marked numerator.
