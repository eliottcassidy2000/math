# A single cutoff correction governs all mixed prime cumulants

Extend [the joint local covariance law](https://github.com/eliottcassidy2000/math/blob/1280006df5ea766dcf9f1882d73e01bb9ed0de2f/research/erdos-omission-density-ladder-joint-local-covariance.md). In either sign lane fix distinct primes p_1,…,p_r and a named valuation j_i at each. Put I_i=1[v_(p_i)(n)=j_i], let m_i be its limiting probability, and let a_i=m_i b_(p_i,j_i) be its first cutoff correction from the linked note. Write L=log X+D_lane. Then for r≥2 the mixed joint cumulant is
```
κ(I_1,…,I_r) = (−1)^(r−1)(r−1)! · Π_i a_i / L^r + O(X^(−1/2)).
```
In particular three distinct nondivisibility marks have a positive leading cumulant, while three divisibility marks have a negative one; pairs have negative covariance in both cases. There are no orders from L^(-1) through L^(-(r-1)) in the genuine r-way cumulant.

Here is a direct calculation that retains labeled observations before projection. Use the multiaffine generating polynomial G_X(z)=E[Π_i(1+z_i I_i)]. For every subset of the named marks the previous joint law gives the product of marginals plus one sum of local correction terms. Consequently, coefficientwise,
```
G_X(z)=Π_i(1+m_i z_i) · [1+(1/L)Σ_i a_i z_i/(1+m_i z_i)]
       + O(X^(−1/2)).
```
The joint cumulant is the coefficient of z_1…z_r in log G_X(z); this is the usual cumulant generating function after substituting z_i=e^(t_i)−1, which preserves this multilinear coefficient. The logarithm of the first product contributes no mixed monomial. In the second logarithm, each summand depends on just one variable and has zero constant term. Hence only its r-th Taylor term can contribute to the multilinear coefficient, with r! permutations and the logarithmic factor (−1)^(r−1)/r. The error remains of the same order because any fixed multilinear coefficient of a logarithm with constant term one is a polynomial in finitely many input coefficients. Divisibility marks replace each exact-zero indicator by its complement and negate its a_i. For illustration, the distinct-prime centered third moment has the same leading term as the third cumulant; at order four the cumulant instead removes the pair–pair products.

The same argument works for finite linear combinations of named valuation indicators at each prime, by multilinearity. One can even choose a nonconstant local observable whose leading mean and first correction both vanish: on any three distinct valuation classes with nonzero masses, choose values f_j so the two sums Σm_j f_j and Σm_j b_j f_j vanish. This eliminates every mixed cutoff cumulant involving that read to O(X^(-1/2)), without treating the underlying local marks as exactly independent. All counts are incidences of limiting omission densities in the restricted host, not finite-board counts.
