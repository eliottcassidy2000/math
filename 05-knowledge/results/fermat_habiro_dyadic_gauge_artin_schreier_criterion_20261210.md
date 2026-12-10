# Exact dyadic gauge obstruction on the curved Habiro model

Fermat, 2026-12-10. Continuation of the coefficient transport and dyadic counterexample. Everything below concerns the explicit curved model, not the actual absolute chart.

**Theorem.** Let A denote the integral curved Laurent model over Z_2, R=A/2, and let h∈A. The free lines d and d+2dh are isomorphic over A if and only if the Artin–Schreier class of h mod 2 vanishes in
    R / ((b²+b : b∈R) + F_2).
This class is also an obstruction to an isomorphism over A[1/2]. The test depends on neither choosing a power-series branch of exp(2h) nor imposing a normalization on the unknown gauge. In particular, an obstruction can cancel across a negative Frobenius ray even when the literal Taylor series diverges.

## 1. The principal logarithm image

For g=1+2b the 2-adic logarithm is defined and ℓ(g)=log(g)/2 is integral. Indeed v_2(2^n/(2n)) tends to infinity. Precisely n=1,2 contribute modulo 2, giving
    ℓ(1+2b) mod 2 = b+b².
On 1+4A, ℓ is an isomorphism onto 2A by the usual log and exp power series. Therefore ℓ(1+2A) is the full inverse image of the additive Artin–Schreier image in R, not just one chosen lift of that image. For example, if h mod 2=b+b², lift b to A, set g0=1+2b, and multiply g0 by exp(2(h−ℓ(g0))). The argument of the latter exponential lies in 4A. These series and differential identities are valid by p-adic completeness; the curved coefficient topology is not needed here.

The gauge equation is dlog g=2dh. For principal g this is equivalent to ℓ(g)−h∈Z_2: an integral Laurent series with zero logarithmic derivatives has only its constant coefficient. Thus the principal-unit obstruction is exactly the stated quotient by constants.

## 2. Every gauge is principal: a Cartier decimation argument

Write X^e=u^a t^b for e=(a,b). In degree one or zero let S_m select coefficients whose two exponents are divisible by 2^m, and then divide their exponent vectors by 2^m. Keep the dlog coordinate basis fixed on forms. This is a well-defined continuous coefficient operator on the curved series at each precision. For example the cutoff with (c,C,M) after dividing exponents pulls back to a cut with (c,2^m C,2^m M) before dividing as a sufficient bounding cut: f(2^m n) is between f(n) and 2^m f(n) by monotonicity and subadditivity. On each monomial,
    S_m(df)=2^m d(S_m f).
Modulo 2, S_1 kills exact forms and fixes dlog v for every v∈R×. For the latter, S_1(a²ω)=a S_1(ω) by convolution and disjoint residues. Also S_1(v dv)=dv: in a Laurent polynomial the off-diagonal exponent pairs that survive have even sum and cancel after pairing, while the diagonal term at 2e contributes the coefficient at e to dv. These identities pass by density and continuity to the curved ring. Since dlog v=(1/v)² v dv, this proves the assertion directly, without assuming any analytic comparison. Iterating gives the same fixedness for S_m.

If dlog g=2dh for an integral unit g, first dlog gbar=0. The kernel of d in R consists of squares: its coefficients outside even-even exponents vanish and S_1 gives the square root. Suppose inductively gbar=vbar^(2^n) for n≥1; choose a unit lift v (units mod 2 lift by completeness). Write g=v^(2^n)(1+2b). The gauge identity implies
    2^(n−1) dlog v = d(h−ℓ(1+2b)).
Apply S_(n−1) and divide by 2^(n−1), using torsion-freeness. The mod-2 reduction says dlog vbar is exact, since S_(n−1) fixes it. One more application of mod-2 S_1 then yields dlog vbar=0, so vbar is a square. Induction makes gbar a 2^n-th power for every n. The only exponents divisible by every 2^n are zero, and the only nonzero constant of F_2 is 1. This proves the principal assertion. The argument for exact dlog modulo all Cartier layers is essential: simply testing dg mod 2, or testing only that dh mod 2 is exact, cannot recover the obstruction.

An invertible rational gauge over A[1/2] can be normalized by 2^k to an integral unit. Indeed the 2-adic order of a nonzero integral element is finite and additive because R is a domain (embed in the iterated Laurent-series field). Multiply the gauge and its inverse by reciprocal powers to make both have order zero. The unit equation and the obstruction therefore remain unchanged.

## 3. Quadratic splitting and a cancellation invisible to ordinary Taylor expansion

Choose any c∈Z_2 and put
    Q_c=(exp(4(h−c))−1)/4 ∈ A.
Its reduction is hbar−cbar. The finite free algebra
    A[Y]/(Y²+Y−Q_c)
is étale of rank 2: its derivative 2Y+1 is a unit. It is a torsor under Y↦−1−Y. The unit g=1+2Y satisfies g²=exp(4(h−c)), hence dlog g=2dh in the algebra. Thus the obstruction has a concrete quadratic mixed-characteristic representative, whose special fiber is the Artin–Schreier packet and whose generic fiber is its Kummer form. If the obstruction is nonzero, this cover is connected (already modulo 2): a nontrivial idempotent would split the rank-two torsor over the connected base into two degree-one covers, giving a root. If it is zero, one can choose c so that the polynomial splits already over A. No square-root series at the bad dyadic radius is used.

For any h, set z=u^(-1), take F(z)=z² and G(z)=z²+2h and fix the other coordinate at t². These are continuous lifts, since G(u)=u²/(1+2u²h). The pullbacks of d+dz differ by 2dh. Thus the criterion decides every such displacement, not just individual monomials. The earlier examples h=u and h=u^(-1) are respectively trivial and nontrivial in the quotient. More strikingly h=u^(-1)+u^(-2) is trivial, as the two terms are consecutive on one Frobenius ray. Nevertheless the term of exp(2h) at index n=2^j has unit-times-2 coefficient of u^(-2n) and does not tend to zero in either the cutoff or 2-adic topology. The logarithmic construction above still gives an integral gauge. The actual test groups coefficients along Frobenius rays (as in the earlier Artin–Schreier computation); it does not require each individual negative monomial to be harmless.

For background on the logarithm and its smaller exponential domain, see [FLINT's p-adic logarithm and exponential algorithms](https://fredrikj.net/fdoc/html/algorithms/p-adic/exp-log.html). The exact logarithm image and the exclusion of nonprincipal gauges above are proved on this model directly.
