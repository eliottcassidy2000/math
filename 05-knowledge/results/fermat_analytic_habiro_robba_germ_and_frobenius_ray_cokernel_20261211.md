# An annular-germ model of the Habiro convergence tests and its Frobenius defects

**Proved for an explicit equal-characteristic model.** On the Robba ring over F_p((u)), put q=1+T. Both analytic Habiro families converge in the filtered stage sense, although no one annulus stage handles every inverse exponent. The relative Frobenius T↦T^p has an explicit additive twisted cokernel: one weighted coefficient sum for each negative prime-to-p exponent, plus a constant only in the untwisted case. In particular T⁻¹ is a concrete nonsplit additive class for every nonzero scalar twist.

This constructs a candidate comparison object for the *displayed convergence tests* in [Scholze, Lecture XIII](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). It does not assert a morphism in the solid analytic category, a realization of Scholze's ring stack, or survival of the actual Tate line. Those comparisons require additional work. It is consistent with the previous [no ordinary Banach evaluator theorem](fermat_analytic_habiro_sharp_finite_horizon_tradeoff_20261211.md).

## A non-Banach model in which both families converge

Let K=F_p((u)), normalized by v(u)=1. For δ>0 let R_δ be the algebra of Laurent series analytic on the half-open annulus 0<v(T)≤δ, with the topology of uniform convergence on each closed subannulus a≤v(T)≤δ, a>0. Equivalently use the Gauss valuations
```
w_x(Σ a_i T^i) = inf_i (v(a_i)+i x),     0<x≤δ,
```
with convergence at the two endpoints for each compact subannulus. The restriction maps for decreasing δ are injective in Laurent coefficients. The union R is the usual Robba ring with a stage bornology: a set is bounded if it lies in and is bounded in some R_δ. Products of bounded sets are bounded by restricting to a common stage. This is the standard annular-germ construction; compare [Kedlaya, §3, the Robba ring and its annulus topologies](https://annals.math.princeton.edu/wp-content/uploads/annals-v160-n1-p04.pdf#page=14). We only use convergence exhibited on a single stage for each sequence below.

In characteristic p, if n=p^a m, p∤m, then the first nonzero coefficient of 1−(1+T)^n is in degree p^a and is a unit. Remaining coefficients are in F_p. In fact 1−q^n is T^(p^a) times a function with unit constant and higher terms of positive degree; its inverse is analytic for 0<|T|<1. Hence
```
w_x(1−q^n)=p^ord_p(n) x,
w_x(u^(−kN) ∏_{n≤N}(1−q^n))=N[x L_p(N)−k],
w_x(u^floor(εN)/(1−q^N))=floor(εN)−p^ord_p(N) x.
```
Here L_p(N)=N⁻¹Σ_{n≤N}p^ord_p(n) tends to infinity. The forward family tends to zero uniformly on each compact subannulus of any fixed R_δ. The ε-inverse family tends to zero in R_δ if δ<ε, since its valuation is at least (ε−δ)N−1 there. If δ≥ε it does not tend to zero on that stage: test the inner boundary x=δ and N=p^a. Thus the stage selection is exact. A fixed-radius field loses some inverse tests; a germ lets the annulus shrink for smaller ε while retaining the local uniform forward convergence.

If convergence is expressed using bounded disks rather than seminorms, the displayed stage convergence still suffices: choose a countable cofinal family of compact subannuli; for a null sequence choose integers b_N→∞ slowly so multiplication by u^(−b_N) leaves it bounded on every member of that family, by diagonal selection.

## The relative Frobenius difference equation on this model

Let Φ be the K-linear substitution f(T)↦f(T^p); it takes R_δ to R_(δ/p). It is relative to K and fixes u. For any scalar λ∈K×,
```
ker(Φ−λ) = K if λ=1, otherwise 0,
coker(Φ−λ) ≅ K/(1−λ)K ⊕ P_−,
```
where P_− consists of overconvergent negative Laurent series supported on T^(−m) with m≥1 and p∤m. Overconvergent here means that coefficients of T^(−m) have valuation at least c m−C for some c>0 and C. The cokernel statement is K-linear; it does not assert an isomorphism of crystalline or solid objects.

To prove it split Laurent series into negative part, constant, and positive part. On the positive part, the equation (Φ−λ)h=f is solved by
```
h = −Σ_{j≥0} λ^(−j−1) Φ^j(f).
```
It converges on every compact subannulus: a positive series has an initial positive exponent, and under Φ^j the Gauss valuation grows at least as a positive constant times p^j once the inner slope is fixed. The linear loss in j from λ does not matter. The homogeneous equation has no positive solutions by its first nonzero exponent.

For the negative part fix m≥1 prime to p and put a_j=[T^(−mp^j)]f. The detector is the convergent weighted ray sum
```
D_m(f) = Σ_{j≥0} λ^j a_j .
```
It vanishes on coboundaries: (Φ−λ)h has a_j=b_(j−1)−λ b_j, with b_(−1)=0, so the weighted partial sum is −λ^(j+1)b_j, tending to zero. Conversely if all D_m vanish, put
```
b_j = λ^(−j−1) Σ_{i>j} λ^i a_i .
```
The recurrence gives the desired solution. Overconvergence is preserved: the exponential bound in m p^i on the original negative coefficients dominates the linear term in i from the scalar powers, uniformly in m and j; the tail bound therefore gives an exponential bound in m p^j on b_j. The same calculation bounds D_m exponentially in m itself. Thus D maps to P_−, and any such sequence is realized by putting its coefficients at j=0 only. The negative kernel vanishes by the same recurrence. The constant part contributes precisely the stated quotient.

For example at λ=u, a constant is a coboundary but T⁻¹ is not: the m=1 detector is 1. In a formal positive-disc model the latter class would never even appear. The useful next test is whether a convergence-compatible comparison from the actual analytic chart preserves any of these negative-ray classes; the present calculation alone cannot establish that.
