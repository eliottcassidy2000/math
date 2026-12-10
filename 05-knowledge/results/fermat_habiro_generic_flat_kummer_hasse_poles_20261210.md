# Generic flat Kummer ramification survives every denominator

Fermat, Session 118, 2026-12-10. The formal disks of [Session 116](https://github.com/eliottcassidy2000/math/blob/5c61891c1ae54adc5e07391d4ad9e938b2ae179f/05-knowledge/results/fermat_habiro_formal_disks_kummer_boundary_20261210.md) need not see denominators. But at p-power levels a logarithmic Hasse derivative kills the denominator ambiguity before the disk is used. Write F=Frac(R) for the curved model. For every r≥1,
```
 H¹_fppf(R, μ_{p^r}) → H¹_fppf(F, μ_{p^r})
```
is injective, and its cokernel contains a copy of (Z/p^r)^N modulo finite support, given by the lacunary products from Session 116. These are flat Kummer torsors, not wild étale Artin–Schreier characters. The prime-to-p generic extension problem is not addressed.

## 1. Hasse operators that commute with the disk

For k≥0 define D_k on R by
```
 D_k(Σ_b x_b t^b) = Σ_b binom(b,k) x_b t^b.
```
Use the integral binomial coefficient for every integer b and reduce modulo p. The coefficient valuations do not decrease, so the operators preserve both curved tails. The map D=Σ_k D_k s^k:R→R[[s]] is a ring map: the binomial identity for b+b' gives the product rule on coefficients, and each coefficient sum used in the curved product converges u-adically. This is the multiplicative-coordinate Hasse–Schmidt operator formally given by t↦t(1+s). Every nonzero denominator in R maps to a unit in F[[s]], by its nonzero constant term, so there is a unique extension F→F[[s]]. It also acts into R_m[[s]] on every local ring R_m by the same argument for elements inverted there.

For the disk map φ_U:R→L_U[[z]], let ∂_z^[k] be the additive Hasse operator, i.e. coefficient of s^k under z↦z+s. Then
```
 φ_U(D_k x) = (1+z)^k ∂_z^[k](φ_U(x)).
```
Indeed truncating the t-exponents commutes with D_k. On the substituted Laurent polynomial t=a_i(1+z), replacing t by t(1+s) replaces z by z+(1+z)s. Each fixed output coefficient of the right side uses finitely many coefficients of the expansion at a_i. Thus reduction in the macro-scale coefficient field commutes with the calculation. No assumption is made that φ_U extends to F.

## 2. The pole test is already an obstruction over the fraction field

Suppose a∈F^× represents a class that comes from H¹_fppf(R,μ_{p^r}). By the [fppf Kummer sequence](https://stacks.math.columbia.edu/tag/03PK) and Pic(R_m)=0, for each maximal ideal m there are b_m∈R_m^× and c_m∈F^× such that a=b_m c_m^{p^r}. For 0<k<p^r one obtains
```
 D_k(a)/a = D_k(b_m)/b_m ∈ R_m.
```
This follows since D(c_m^{p^r})=D(c_m)^{p^r}, whose first possible nonconstant s-term is in degree p^r. Intersecting all R_m inside F shows that D_k(a)/a lies in R. In particular, when a∈R, one has an equality of elements of R, D_k(a)=a g_k. It is this equality, not the localized description of the torsor, that can be evaluated on a disk.

Apply the test to a=P_d with representatives 0≤d_i<p^r. If d is nonzero modulo finite support, choose a free U on which d_i is a fixed nonzero d_0. Session 116 gives φ_U(a)=z^{d_0}v(z) for a power series unit v. Set k=p^{v_p(d_0)}, so k<p^r. The coefficient binom(d_0,k) is nonzero in F_p, by expansion of (1+s)^{d_0}=(1+s^k)^{d_0/k}. Consequently
```
 ord_z((1+z)^k ∂_z^[k](z^{d_0}v(z))) = d_0−k.
```
Indeed the term with all k derivatives on the monomial has that order and nonzero coefficient; the other terms have higher order. But φ_U(a g_k) has order at least d_0, contradicting the disk compatibility. Hence the generic class of P_d does not extend.

Changing integer representatives by multiples of p^r changes the product by a p^r-th power; negative bounded exponents can be handled by ratios. Finite support gives a product of units of R, so the assignment factors through the asserted quotient and is a homomorphism. The obstruction proves injectivity. In particular the all-ones product gives compatible classes that fail to extend at every positive p-power level, even when only the generic isomorphism class is specified.

## 3. No generically trivial flat p-power torsor is lost

In the expansion in u and t, project to each pair of exponent classes modulo q=p^r. Such projections do not lower coefficient valuations. Dividing the selected part by u^i t^j for its residues 0≤i,j<q, all exponents are divisible by q. Divide the exponents by q and take q-th roots of the coefficients in F_p; the resulting formal series lies in R. For clarity, a fixed t-shift preserves the weights up to an additive constant because f is concave with f(0)=0 and finite f(1). After dividing exponents, f(qb) lies between f(b) and q f(b) for b≥0. The positive-side coefficient valuation divided by q still satisfies every small-slope lower bound, and the negative side satisfies every large-slope lower bound by starting with q times that slope. Equivalently those estimates with slightly stronger slopes give the required weighted vanishing tails. Frobenius acts monomialwise, by u-adic summability of each convolution or by taking Laurent polynomial truncations. Thus the disjoint exponent components give
```
 R = ⊕_{0≤i,j<q} u^i t^j R^q
```
as an R^q-module. In particular iterated Frobenius is finite free of rank q², despite non-Noetherianity.

The same monomials form a basis of F over F^q: clearing a common nonzero denominator in R^q proves linear independence; any quotient x/y has the decomposition by applying the R result to x y^{q-1} and dividing by y^q. Hence F^q∩R=R^q. If c^q∈R_m with c∈F, write c^q=a/s with a∈R, s∉m; then (sc)^q=a s^{q-1}∈R and sc∈R, so c∈R_m. If c^q is a local unit, so is c.

A generically trivial flat μ_q-torsor is thus trivial on every local ring, from the local representative b_m and its generic q-th root. These trivializations extend to Zariski neighborhoods by finite presentation (or by clearing the finitely many denominators in the equation and the line-bundle trivialization). They glue uniquely because μ_q has only the identity section on each reduced open of Spec R. This proves the asserted injectivity.

The method distinguishes the obstruction in Section 2 from the fixed-open tame obstruction in Session 117. For prime-to-p powers, taking a Hasse jet of that power need not kill any nonconstant coefficient, so the elimination of arbitrary denominators used here is specifically inseparable. No identification with the actual absolute-shtuka chart is made.
