# Adaptive Erdős 25 moment envelopes have arbitrary fractional correction orders

**Proved as an abstract compact-law result**, motivated by Gauss's square-root cubic correction and Hadamard's moving maximizer. It is not an arithmetic #25 counterexample.

Let compact K carry continuous m,b, M=max m and b0=min b on {m=M}. Set Δ=M-m and w=(b0-b)_+. Let 0<α<1, γ=1/(1-α), β=1+γ. Suppose F_p(λ)=p m(λ)-p² b(λ)+o(p^β) uniformly in K. (For α<1/2 a uniform O(p³) remainder suffices; for larger α higher Taylor terms must actually be retained or vanish.) Define K_α=limsup_{Δ↓0,Δ>0} w/Δ^α, zero for an empty approach.

Then
    limsup_{p↓0} (sup_K F_p - pM + p²b0)/p^β
      = (1-α) α^(α/(1-α)) K_α^(1/(1-α)),
with extended value infinity. If α=1/2, the constant is K_α²/4, exactly Gauss's square-root gain when no fixed-law cubic term is present.

Proof: the leading expression after normalization is -t + (w/Δ^α)t^α, t=Δ/p^γ, because 2+αγ=β. For p small any positive gain requires Δ→0, since w is bounded on K. If actual b0-b<=0 there is no positive gain. When K_α is finite, bound the ratio by K_α+ε in that neighborhood; maximize -t+k t^α at t=(αk)^γ, giving the stated constant as ε→0. A leading-face point with b=b0 gives 0. For a sequence with ratio→K_α>0 choose p=Δ/(αw), tending to zero. This forces t=(α w/Δ^α)^γ and attains the displayed expression along the sequence. If K_α=∞ the same choice proves unbounded limsup. If the ratio can be achieved with Δ=(αK_α)^γ p^γ(1+o(1)) for every small p, the limsup becomes a limit.

For a polyhedral moment body, locally w<=CΔ by its finite edges, so the residual is exactly zero for sufficiently small p when the model has only these two terms.

## Every fractional order is realized by d<=2

Take no original-hit carrier, W=0. Let d in {0,1,2}, with probabilities
    Pr(d=2)=1/4-x^α,
    Pr(d=1)=1/2+2x^α-x,
    Pr(d=0)=1/4-x^α+x,
on 0<=x<=ε for small fixed ε. Then m=1-x, b=1/4-x^α exactly and the thinning curve F_p=E[1-(1-p)^d]=p(1-x)-p²(1/4-x^α). No cubic or higher terms exist for *any* fixed law. Yet optimizing over x yields the exact gain Cα p^β with Cα=(1-α)α^(α/(1-α)) for sufficiently small p. As α ranges (0,1), β ranges (2,∞). For instance α=1/3 produces p^(5/2) with coefficient 2/(3√3); α=2/3 produces p^4 with coefficient 4/27. Thus even a three-point extra-multiplicity law can generate every real correction exponent above two; a cubic expansion is not necessarily the next valid scale.

## Occupied scales are indispensable at every exponent

Restrict x to {0} union {2^(-2^j): j>=J}. Compactness and probabilities are unchanged. Its convex hull has the same optimized linear response. The limsup normalized gain is still Cα. But along p^γ=sqrt(x_j x_(j+1)), every normalized t=x/p^γ tends either uniformly to zero or uniformly to infinity, so the former gain tends to zero and the latter is negative. Hence liminf zero. This establishes that a local Hölder exponent and its limsup constant do not alone determine the optimized correction coefficient.

## Three archive mechanisms
- [Pollock overlap fractional persistence](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/weil_pollock_code_fractional_persistence_exponent_20261211.md): an integer-moment ladder can hide a genuine fractional obstruction. Here an exactly quadratic fixed-law family has arbitrary noninteger optimized orders.
- [Ulam common-prefix finite-abelian subgroup polygon](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/ulam-common-prefix-finite-abelian-subgroup-polygon.md): the finite convex polygon exposes supporting prices and attainability separately. A finite polygon's linear boundary here precludes fractional bonuses; a curved or infinitely edged boundary allows them.
- [Rule126 feasible-edge exponential convergence](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/euler-rule126-exponential-feasible-edge-rate.md): near an actual feasibility edge, the inverse Hölder scale changes the rate. Here Δ∼p^(1/(1-α)); missing that occupied scale destroys a full asymptotic constant.

Actual #25 empirical limits could have much more constrained geometry: no such law has been realized arithmetically.
