# The vertical seam in an irregular q-Gaussian bank

Euler's rank-18 example separates the common polynomial over Q from the integral ideal. Here is a finite classification of the *support* and a uniform formula for the depth of every cyclotomic reading. It applies to arbitrary banks of Gaussian binomial reads, not merely consecutive or divisor depths.

## 1. The bank and its fibres

Given a nonempty bank K at rank n, define S_k={2<=e<=n : k mod e > n mod e}. The factorial product formula for [n choose k]_q gives one copy of Phi_e for each e in S_k, and no other copies. Put G=product over the intersection, E_k=S_k minus that intersection, F_k=product_{e in E_k} Phi_e, I=(F_k). For a prime p write C_{p,m}={m p^a : a>=0}, where p does not divide m.

**Exact support criterion.** The original ideal is (G) iff for every p<=n and p-free m some E_k misses C_{p,m}. If instead every E_k meets it, the corresponding maximal ideals in the support of Z[q]/I are exactly (p,f), for every irreducible factor f of Phi_m mod p. This holds even if the bank did not contain 1 or consecutive depths.

Proof. The polynomials F_k have gcd 1 over Q[q], so I contains a nonzero integer by clearing denominators in a polynomial Bezout identity. Reduction modulo p then finds all support. In characteristic p, Phi_{mp^a} has the roots of Phi_m, each with multiplicity phi(p^a); this follows by taking the quotient of Phi_m(q^{p^a}) by Phi_m(q^{p^{a-1}}) when a>0. For distinct p-free m these root sets are disjoint and each Phi_m is squarefree, since q^m-1 is. For p>n every relevant chain contains at most one index <=n and no index belongs to every E_k. This proves the criterion.

## 2. The integral depth of a marked reading

Read the residual bank at a primitive d-th root zeta_d in O_d=Z[zeta_d]. For a prime P above p, let s=v_p(d), m=d/p^s. Normalize v_P(p)=phi(p^s) (including phi(1)=1). Then
\[
v_P\big(I(\zeta_d)\big)=\min_{k\in K}
\begin{cases}
\infty,&d\in E_k,\\
\displaystyle\sum_{a:\ mp^a\in E_k}\phi(p^{\min(a,s)}),&d\notin E_k.
\end{cases}
\]
In particular the valuation is the same for every P above p. In the unramified reading d=1 this is just the *minimum count* of surviving p-powers in a bank member, not the count of shared p-powers. More explicitly, the excess valuation of gcd_k binomial(n,k) over G(1) is the minimum row sum of the residual p-power incidence matrix. Thus common polynomial, depth-zero support, and positive depth of a reading are separate measurements.

Proof. Write zeta_d as its tame and p-primary parts. Tame roots of order dividing m remain distinct modulo P. If e=mp^a, precisely the phi(p^a) primitive e-th roots with the same tame part can have nonunit differences from zeta_d. Work in the compositum containing those roots. If a != s, the quotient of the two p-primary parts is primitive of order p^max(a,s); each difference therefore has p-adic valuation 1/phi(p^max(a,s)) under normalization v(p)=1. (The same argument includes s=0 or a=0, as long as they differ.) Summing the differences and renormalizing yields phi(p^min(a,s)). If e=d the factor is zero, and outside the chain the factor is a unit. Products add depths; generators take a minimum.

## 3. When the marked readings glue back exactly

At any supported (p,f), if one generator F_k has just *one* factor Phi_d on the corresponding chain, that whole factor belongs to I locally: its other factors are units there. Consequently Z[q]/I localized there is exactly the corresponding DVR quotient of O_d by the power in §2. The anchor k may change with (p,f). If the condition holds everywhere, multiply the local indices to get the global index. For a bank of two rows the index has a separate exact formula with no anchoring hypothesis:
\[
|\mathbf Z[q]/(F_1,F_2)|=\prod_{d\in E_1}\prod_{e\in E_2}|\operatorname{Norm}_{\mathbf Q(\zeta_d)/\mathbf Q}(\Phi_e(\zeta_d))|.
\]
In fact the left side is the absolute determinant of multiplication by F_2 on the free lattice Z[q]/F_1. Factoring over Q and applying the valuation formula yields the expression. Each pair contributes 1 except when the larger index is a prime-power multiple of the smaller; then its contribution is p^phi(smaller).

For arbitrary banks a conductor bound retains exactly where the unglued readings can disagree. Choose an anchor F_a and let R=Z[q]/F_a, contained in S=product_{d in E_a} O_d by evaluation. Its conductor in S has d-component (F_a/Phi_d)(zeta_d)O_d. To see this, isolate a component using its idempotent in S; integral elements supported there that belong to R come from polynomials divisible by every other factor, hence by their monic product. Conversely every such multiple is obtained. If J=IS is the product of the evaluated ideals and C is that conductor, then CJ is contained in the image of I in R, which is contained in J intersect R. So any further discrepancy is supported only where two anchor factors meet along a p-power chain.

## Example

For Euler's rank 18, bank {1,6}, G=Phi_9 Phi_18, the first residual row is Phi_2 Phi_3 Phi_6. The seam at d=2 has depths 2 in characteristic 2 and 1 in characteristic 7; the seam at d=3 has depth 1 in characteristic 5 and residue degree 2. No other seams occur. The full quotient has index 28*25=700; read at q=1, the index of the residual ideal becomes 2. The example thus distinguishes the horizontal gcd, the vertical index, and the integer read in one diagram.
