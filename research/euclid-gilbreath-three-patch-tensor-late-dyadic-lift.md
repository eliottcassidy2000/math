# Gilbreath three-patch tensor: arbitrary first 2-adic lift depth

Extend [Heraclitus's three-patch kernel](https://github.com/eliottcassidy2000/math/blob/6c65cd2f7f2f206379b5c85726693973cf0b3220/research/heraclitus-gilbreath-three-wall-patches-frobenius-smith.md) from c=q to narrow third strips. Let q=2^s, 1<=c<=q, d=q+t with 0<=t<c. In the signed polynomial wall model the three columns spaces are X^q V_t, Y^q V_t, S^c V_(d-c), with Y=X+S. Do not identify these with unconstrained flips of genuine prime gaps.

**Exact first Smith layer.** If c>=2 and t<=c-2, let m be the largest power of two less than c. The first nonunit Smith exponent is

    e = s - log2 m.

Its multiplicity is

    min(t,c-1-m) - max(0,t+1-m) + 1.

In particular c=2,t=0 has its single hidden direction repaired at modulus 2q, not at modulus 4 (except when q=2). That is an arbitrarily late first dyadic lift *even though all three patches are pairwise independent modulo 2*. More generally if t<m and t<=c-1-m then every hidden direction is repaired exactly at that exponent. At t=c-1 the residual target has no rows and the original binary relations survive rationally; when c=1 this is the only case.

**Proof.** Work in coordinates (X,S), which is an integral unimodular change on homogeneous coefficients. Eliminate the primitive disjoint monomial blocks X^q V_t and S^c V_(d-c). Only rows indexed by S exponent j=t+1,...,c-1 survive. The remaining block, from Y^q V_t, has column k=0,...,t indexed by X^(t-k) S^k and entry binom(q,j-k). All j-k lie between 1 and c-1 inclusive. For 1<=u<q, v2(binomial(q,u))=s-v2(u): the remaining factor in binomial(q,u)=q/u * binomial(q-1,u-1) is odd. Therefore the block is divisible by 2^e, and its reduction after dividing is exactly the partial identity j=m+k; m is the only positive multiple of m below c. Its rank is the displayed multiplicity, because the contributing k have different rows. It is positive for t<=c-2. Smith factors of the original block split into unit factors from eliminated columns and the residual factors; thus no smaller positive valuation appears. For c=2,t=0 the residual matrix is [q], proving the precise modulus statement. All coefficients here are from the normalised wall chart in the linked note. The polynomial model shows a limitation of low-bit lifts, not a counterexample on actual primes, nor a bound on wheel 2203.

Concrete examples: for q=8,c=2,t=0 after stripping the common factor, the residual matrix has just one row and its entry is 8. For q=16,c=6,t=1 the two pivot rows are 4,5 and both residual Smith factors have 2-adic valuation 2. For q=16,c=6,t=2 two factors have valuation 2 and the third has valuation 4: the residual 3×3 determinant is 7,768,320 and has 2-adic valuation 8.
