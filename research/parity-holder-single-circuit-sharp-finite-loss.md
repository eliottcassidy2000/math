# A single circuit: exact worst weighting and the rate of the one-bit loss

[The missing-type-rank bound](https://github.com/eliottcassidy2000/abstract-structures/blob/070711b092f545d3cde16a439295ec89e60598a3/research/parity-holder-nullity-sharp-comparison-gap.md) gives at most one bit of optimized Hölder loss per type relation and shows this is sharp in the limit. For a single circuit, **equal type costs are exactly worst at every finite length**, and the approach to one bit has a precise scale.

Merge parallel copies, take m≥3 distinct types with one full-support relation, and give type i any cost a_i=−log z_i>0. The simplified codeword sum is that of the even-weight binary code. Let H be the optimum log Hölder certificate and G_m the supremum of H−log Z over all these costs. Then

    G_m = max_(0<w<1) [
      (m−1) log(1+w^(m/(m−1))) − m log(1+w)
      + log 2 − log(1+((1−w)/(1+w))^m)
    ].

Every maximizing finite cost vector is uniform, with w=e^(−a_i). The following asymptotics hold as m→∞ (logs natural):

    log 2 − G_m ~ (log m)^2/(2m),
    2m w_m = log m − log log m + log 2 + o(1)

for **any** maximizing w_m. Disjoint sums of circuits therefore have additive optimized losses with this exact finite-size correction block by block.

## Clip saturated coordinates, then use symmetry at fixed total cost

The matroid is U_(m−1,m), so the [optimal basis-marginal formula](https://github.com/eliottcassidy2000/math/blob/9288985a5ecf6ff2863761ca927f6249c4bd9e0a/research/parity-gaussian-principal-partition-and-exact-holder.md) gives p_i=min(1,a_i/c), where c is the positive threshold making Σ p_i=m−1. This follows also from the one-dimensional constrained derivatives. Write F(a)=log(1+e^(−a)). The exact codeword log is

    log Z = Σ_i F(a_i) − log 2 + log(1+Π_i tanh(a_i/2)).

For a saturated site a_i≥c, its contribution to H equals F(a_i). Clip all such a_i to c. The old marginals remain optimal and the difference H−Σ_i F(a_i) does not change there. The product of tanhs decreases, so the loss does not shrink, and strictly increases if any cost exceeded c. After clipping every a_i≤c and Σ a_i=(m−1)c. Here H=(m−1)F(c). Keeping the total cost fixed, replace every cost by its average: H is unchanged and log Z decreases by symmetry and convexity of log-sum-exp. The convexity is strict for distinct finite cost vectors, since the even-support vectors span R^m for m≥3 (use the pair vectors e_i+e_j). Thus finite maximizers must be uniform. In the uniform variable w the loss tends to zero at both endpoints, and is positive inside by the strict Hölder comparison for dependent types. This proves the exact formula and existence of an interior maximizing w.

## The asymptotic deficit and optimizing tilt

For a=−log w define L_m(a)=mF(a)−(m−1)F(ma/(m−1)). The deficit from one bit is

    R_m(w)=L_m(a)+log(1+((1−w)/(1+w))^m).

The derivative in s of s F(ma/s) on [m−1,m] is E(ma/s), with E(x)=F(x)+x/(1+e^x), the Bernoulli entropy at success probability (1+e^x)^(-1). This gives E(ma/(m−1))≤L_m(a)≤E(a), and L_m increases with w. For w=log m/(2m), the entropy bound gives R_m(w)≤(1+o(1))(log m)^2/(2m), since the parity term is O(1/m). For a fixed ε>0, if w≥(1−ε)log m/(2m), the lower entropy bound gives at least (1−ε+o(1))(log m)^2/(2m). If w is smaller, the parity term is at least m^(−1+ε+o(1)), much larger. This proves the leading asymptotic on letting ε go to zero. Comparing also with w≥(1+ε)log m/(2m) shows every optimizing w_m is asymptotic to log m/(2m).

For the next term set delta=1/(m−1) and t=(1−w)/(1+w). Differentiating the deficit and canceling the common factor m gives the interior optimum equation

    1−w^delta = [2 t^(m−1)(1+w^(1+delta))]/[(1+w)(1+t^m)].

Since w_m~log m/(2m), this implies t^m=(1+o(1))log(1/w_m)/(2m). Taking logs and using m log t=−2m w_m+o(1) gives the displayed optimizer expansion. No claim of uniqueness of that scalar optimizer is needed.

## Archive threads

- [A000568 and forgetting the marks](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/05-knowledge/results/hardy_a000568_verified_frontier_20261211.md) distinguishes which physical data can be dropped without losing the target. Type costs must remain separate through saturation here, even though the maximizer later equalizes them.
- [Odd-cell zero-slot gluing](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/05-knowledge/results/odd_cell_gluing_20261023/ZERO-SLOT.md) keeps a position whose immediate cost vanishes. Saturated coordinates likewise have zero net contribution to H−ΣF yet still enter the parity product.
- [The square-marked Pell first-drop phase](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/research/collatz-square-marked-pell-ladder-first-drop-phase.md) has two scales that balance in a transition window. Here the two competing terms are entropy and parity relaxation.

This result prices a certificate for abstract sign models. It does not replace the fixed Liouville estimate in the Hardy–Littlewood reduction.
