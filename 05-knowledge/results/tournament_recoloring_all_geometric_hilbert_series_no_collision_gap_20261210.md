# No collision gap: full Hilbert series of every decoded recoloring kernel

2026-12-10. Complete [Euler's two-alphabet construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796912606806619) and extend [the full two-excess calculation](tournament_recoloring_two_excess_full_geometric_hilbert_series_20261210.md) to all excesses. Higher Taylor coefficients at a merged group supply exactly the divisibility needed by Lagrange interpolation. There are no extra collision-supported residuals over Q.

In the symmetric polynomial ring on k cycle slots let \(I_q\) consist of polynomials vanishing whenever at most q distinct slot values occur. This is the *decoded geometric* recoloring kernel, not the extra trace cancellations in the ordinary unmarked observation. For \(r>q\) set \(h=k-r\) and use \(m=(m_1,\ldots,m_r)\) for positive multiplicities summing to k. Then
\[
 \operatorname{Hilb}(I_q;t)
   =\sum_{r=q+1}^{k}
       t^{r(r-1)}
       \frac{{k-1\brack k-r}_t}{\prod_{j=1}^r(1-t^j)} .
\]
Here t grades slot degree; for the odd-cycle ledger the total support degree is 3k plus twice that degree.

## First visible multiplicities and the residual register

On the r-value stratum any \(f\in I_{r-1}\) specializes to
\[
        f(y_1^{[m_1]},\ldots,y_r^{[m_r]})
                 =\Bigl(\prod_i m_i\Bigr)\Delta(y)^2 A_m(y).
\]
The divisibility by the squared Vandermonde follows from the vanishing and first derivative on every merge face (the [previous geometric threshold](tournament_recoloring_fixed_stratum_first_subdiscriminant_20261210.md)); the multiplicity product is a harmless rational normalization. The family \(A_m\) is equivariant under relabeling the r values. The kernel of this residual map is \(I_r\).

Write \(F(Z)=\prod_i(Z-y_i)\) and \(K=\mathbb Q[y_1,\ldots,y_r]^{S_r}\). A polynomial symmetric in h extra variables \(z_1,\ldots,z_h\) over \(K\), taken modulo each \(F(z_j)\), evaluates onto the two-alphabet residuals by assigning \(m_i-1\) extras to value \(y_i\). Every such polynomial A lifts to \(I_{r-1}\) by summing \(\Delta(x_J)^2 A\) over all r-slot subsets J, evaluating the distinct alphabet on J and the extra alphabet on its complement. At an r-value pattern, exactly \(\prod m_i\) terms survive with the same two alphabets. What remained to show is that **every** geometric family \(A_m\) has such an integral-in-y representation, not just one after inverting the discriminant.

## Taylor order controls multiplicity degree

Fix \(y_2=u,\ y_1=u+\delta\) near the simple collision of the first two roots. Work generically in u and the remaining \(y_i\). Fix all multiplicities outside these two roots and their combined size M. For any integer \(0\le a\le M\), let \(f_a(\delta)\) be the specialization with exactly a of those M slots shifted from u to \(u+\delta\). At each power \(\delta^\ell\), the coefficient is the evaluation of a polynomial in a of degree at most \(\ell\): group the Taylor contributions by the number j of distinct moved slots hit by the derivatives. Symmetry at the common starting value makes each such contribution a fixed multiple of \(\binom a j\), with \(j\le\ell\), independently of a. At a=0 or M the configuration has at most r−1 values for every δ, hence both evaluations are zero. Therefore that coefficient polynomial is divisible by \(a(M-a)\).

The factor \(\Delta(y)^2/\delta^2\) is a unit at the generic collision and independent of a. Dividing the coefficient calculation by \(a(M-a)\), the fixed outside multiplicities, and \(\Delta(y)^2\) shows:
\[
       [\delta^j]\,A_{(a,M-a,m_3,\ldots)}(y)
                  \text{ is polynomial in }a\text{ of degree }\le j.
\]
This is a stronger compatibility than mere agreement at the face: every Taylor order imposes its own finite-degree interpolation constraint.

## Clearing every local pole without a discriminant factor

Over the rational function field of the ordered y's, the unique normal-form interpolation polynomial in h extra variables uses the product Lagrange selectors \(L_i(z)=F(z)/[(z-y_i)F'(y_i)]\). Sum over all ordered assignments of extras to roots with their respective values \(A_m\); the sum is symmetric in the extras, equivariant under relabeling roots, and has degree less than r in each extra.

At \(\delta=0\), selectors \(L_1,L_2\) have at most simple poles with opposite residues, so \(L_1+L_2\) is regular there. Fix which extra slots go to roots other than 1 and 2, including their chosen roots. Among the remaining s slots let b be the number going to root 1 (so a=b+1 above). At Taylor order j the weight is a polynomial in b of degree at most j. Expand it in falling factorials of b. A falling factorial of degree l weights the assignments by \(l!\) times the sum over l marked slots all sent to root 1. Summing over the remaining slots yields a product with at most l factors \(L_1\) and all other factors \(L_1+L_2\). It has pole order at most l≤j, so the prefactor \(\delta^j\) cancels the pole. Terms of Taylor order ≥s already give no pole because s is the largest possible order from s slots. Contributions from the fixed other roots are regular. This proves regularity at each simple pair-collision prime. The only candidate denominators were products of root differences, so all coefficients are polynomials in y. Their invariance under root relabeling puts them in K. Thus the two-alphabet module is exactly the full residual module.

## Hilbert series

In the extras quotient by the monic equations \(F(z_j)\), the reduced monomials with each exponent <r form a free K-basis. Taking symmetric extras gives the orbit-sum basis \(0\le e_1\le\cdots\le e_h<r\), with degree generating function the Gaussian binomial \({r+h-1\brack h}_t={k-1\brack k-r}_t\). Evaluation is injective by separated-root interpolation over the fraction field and torsion-freeness over K. Including the \(\Delta^2\) degree shift gives the rth graded quotient \(I_{r-1}/I_r\). Sum over r=q+1,…,k, with \(I_k=0\), to obtain the displayed formula. It recovers the exact small-excess and first-layer dimensions as special cases, and does not make any recovery assertion for the ordinary trace once distinct occupancy channels are summed.
