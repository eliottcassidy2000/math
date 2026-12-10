# Exact two-sided odd/odd constants for parity-selective Liouville controls

For an irrational x let λ_+(x), λ_−(x) be the upper and lower liminf of q²|p/q−x| over reduced fractions with both p and q odd. Consider
`x=[0;E₁,1,E₂,1,…],`
with all E_i even and ≥6. The [exact upper two-candidate formula](https://github.com/eliottcassidy2000/math/commit/82a6f58e32ff7d0ee7f519cad1604c2503fdfc94) uses only odd-indexed blocks. The opposite side is simpler: it uses only the convergent in each even-indexed block.

In particular, fix any even e≥6, take E_i=e for even i and let E_i tend to infinity along odd i. Then
`(λ_+(x), λ_−(x)) = (2−1/(e+2), 1/(e+2)).`
The growing subsequence can be chosen to make x Liouville. For instance, e=6 produces a Liouville example with exact pair (15/8,1/8): ordinary approximants approach arbitrarily well, but the two parity-constrained sides both have positive, unequal limiting constants.

## The lower formula

Use the basis at the even convergent n=2i−2, and write (p,q)=a C_n+b C_(n−1). Put ρ_i=q_(n−1)/q_n, θ_i=[0;1,E_(i+1),1,…], S_i=E_i+θ_i+ρ_i, and u=q/q_n. Use the unique block q_(n−1)≤q<q_(n+1), so ρ_i≤u<S_i. The signed upper coefficient is u(b−u/S_i) by unimodularity, hence lower approximants have b≤0. Those with b≤−1 have lower coefficient u(u/S_i−b)≥ρ_i≥6/7 after the first block. For b=0, reduction forces a=1, and C_n is odd/odd exactly when i is even. These candidates have coefficient 1/S_i≤1/6, so all b≤−1 can be discarded from the lower liminf. Therefore
`λ_−(x) = 1 / limsup_{i→∞, i even}(E_i+θ_i+ρ_i),`
with 1/∞=0. In particular λ_−=0 exactly when the even-indexed digits are unbounded, regardless of the odd-indexed growth.

## Parity-selective large digits

The neighboring tails obey the maps T_E(z)=(E+z)/(E+z+1); one has ρ_i=T_(E_(i−1))(ρ_(i−1)) and θ_i=T_(E_(i+1))(θ_(i+1)). On even i both tails tend to 1 because the adjacent odd digits diverge; thus λ_−=1/(e+2). On odd i, the immediate neighbors have digit e, and the next neighboring tails tend to 1. Hence both ρ_i and θ_i tend to T_e(1)=(e+1)/(e+2). The two upper endpoints tend respectively to 1+ρ_i and 1+θ_i as E_i grows, giving λ_+=2−1/(e+2).

More generally, if the even-indexed digits are eventually bounded by e, then on every sufficiently late favorable upper block both tails are at most T_e(1). The upper endpoint formula gives λ_+≤2−1/(e+2), a sharp bound for this whole class even if ordinary approximation is Liouville. This follows from limiting only the adjacent even digits, not all partial quotients. To make the displayed example Liouville, choose each growing odd digit greater than q_(2i−2)^i (and tending to infinity): the ordinary convergent C_(2i−2) then has distance below q_(2i−2)^(−i−2), but exactly these convergents have the wrong parity.

The construction concerns comparison controls and does not classify the specific analytic ratio from the cosine-gate problem.
