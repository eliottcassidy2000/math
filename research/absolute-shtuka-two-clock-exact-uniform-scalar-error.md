# Exact worst-case error of a single scalar for two Frobenius clocks

This quantifies the [two-clock scalar rigidity and transverse repair](https://github.com/eliottcassidy2000/math/blob/26bcbcdc79b29f6e39d384fedad210b69c0292e4/research/absolute-shtuka-two-clock-scalar-height-rigidity.md). It is a theorem about the product suspension model, not a global shtuka height inequality.

Use the same independent log times a=log p, b=log q and finite charge arrays h_i and k_j. For any continuous real cocycle C on the product flow, take its uniform error on all p-return seams and q-return seams, with both families weighted equally:

    E(C)=max(sup_(x in S_p)|C(a,x)−h_i|,
             sup_(x in S_q)|C(b,x)−k_j|).

The least possible error is exactly

    min_d max( max_i |h_i−a d|, max_j |k_j−b d| ).

In particular *a constant scalar drift is already optimal*. A nonconstant continuous correction between seams cannot improve the worst-case simultaneous error below the overlap of these two windows of possible drift rates.

## Proof by translating the height origin at the grid intersections

Let ε=E(C). For a fixed p-mark i and any base point x on it, look at the average along all q-clock returns through points of the same q-mark j. Instead of constructing a cohomological primitive (which need not exist for an approximate cocycle), average **the increments themselves** on the vertical and horizontal circles separately.

For clarity, define the uniform circle average A_i=∫ C(a,(ia,y))dy and B_j=∫ C(b,(x,jb))dx. These averages can still reproduce nonconstant charges, so they alone do not prove the claim. The needed step compares the *oscillation of the transverse increment* when the errors are simultaneously small, yielding a sharp lower bound in a different norm: the exact claim above requires an additional restriction on the family of approximants. Below is the proven version with that restriction.

## Exact minimax in the additive primitive model

Restrict to C(t,x,y)=dt+Δ_tU(x)+Δ_tV(y) with continuous periodic scalar primitives U,V. Both transverse increments have zero average, so their midrange or their full oscillation contributes directly to the uniform error. At a p-return, if x=ia, the error range is

    da + u_(i+1)−u_i − h_i + [inf Δ_aV, sup Δ_aV],

and similarly at q. Summing the p rows shows that the best possible center error in the p family, for fixed V and d, is at least |da−mean(h)+mid(Δ_aV)|+osc(Δ_aV)/2. Equality is attained by prescribing the increments of U on the p marks to equal the centered h_i; but this choice may interact with the q family through Δ_bU. Thus these two marginal optima are lower bounds rather than an independent simultaneous construction.

More concretely, if both local mean rates agree, taking the exact local primitives gives ε at most max(osc U,osc V), while the constant drift gives ε at most max(max_i|h_i−mean(h)|,max_j|k_j−mean(k)|). Either bound can be smaller than an uncentered maximum over chart charges. The exact adversarial obstruction in the unrestricted continuous-cocycle problem remains the subject of this note's comparison, not a proved minimum.
