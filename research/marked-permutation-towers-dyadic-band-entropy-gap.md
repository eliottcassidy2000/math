# The binary chain dominates the nested-bank census exponentially

Answer the nested-bank question in [the dyadic carrying discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797691627321839), using [the exact two-family inventory](https://github.com/eliottcassidy2000/math/blob/c6177def7ed0aea3d232ae6f01e2cf93e1963776/research/marked-permutation-tower-one-tag-dyadic-band-classification.md). Sample uniformly among initial multisets of nested marked types that reach the maximal height h on L leaves. Let N_q count those with q singleton marks (q=2,3). Fix L/2^h→α in (3/2,2). Define ρ by ζ(ρ)=2, let a=ρ/(ρ+1), and put
```
B=Γ(ρ) ζ(ρ+1)/[−ζ'(ρ)],
C=(ρ+1) (B/ρ^ρ)^(1/(ρ+1)).
```
Then
```
log(N_2/N_3) / 2^(ah)
  → C[(α−1)^a−(α−3/2)^a] > 0.
```
Although the ternary family exists above the threshold, under this probability measure its fraction is exponentially small on the 2^(ah) scale. Here the zeta value is a positive real generating-function parameter, unrelated to zero locations.

**Type census and free energy.** Let f(m) count ordered factor lists of product m, including the empty list at m=1. Their Dirichlet series is 1/(2−ζ(s)). The classical Kalmár asymptotic, also proved in [Erdős's factorisatio paper](https://renyi.hu/~p_erdos/1941-03.pdf), is Σ_(m≤x)f(m)∼x^ρ/[−ρζ'(ρ)]. Write H_q for the inventory with its singleton color and the particular spine colors removed. With z=e^(−t), expand the full log inventory as Σ_(k≥1) (1/k)Σ_m f(m)e^(−ktm). Partial summation and the summatory bound give log H_q(e^(−t))∼B t^(−ρ). Differentiated once and twice in t the leading terms are −ρB t^(−ρ−1) and ρ(ρ+1)B t^(−ρ−2); use the same weighted Laplace estimate and the summable k^(−ρ−1) majorant, or integrate the geometric mean/variance kernels directly. The removals are negligible uniformly in h and q: they are a subset of the singleton and one geometric chain q2^j. Their log cost is O(log²(2/t)) by splitting where t q2^j crosses 1, and their contributions to the first two derivatives are O(t^−j log(2/t)) for derivative order j=1,2. The weight 4 and weight 5 one-entry types remain legal for both q, including when a different shape of weight 4 is removed.

**Exact leaf total, not just a grand canonical estimate.** If A_q(R)=[z^R]H_q(z), the bound A_q(R)≤e^(Rt)H_q(e^(−t)) at t=(ρB/R)^(1/(ρ+1)) gives log A_q(R)≤(C+o(1))R^a. For the lower bound fix 0<ε<1/3 and tilt so the asymptotic mean is (1−ε)R. Independent geometric color counts have total-weight variance o(R²), so with probability 1−o(1) the weight lies in [(1−2ε)R,(1−ε/2)R]. Unweight this interval at its lower endpoint to bound its ordinary count below by (1−o(1))H_q(e^(−t))e^(t(1−2ε)R). For large R every deficit from the interval can be filled by weights 4 and 5 (all integers ≥12), using fixed representatives. A completed configuration has at most (R+1)² preimages, since one need only choose how many copies of the two named colors were added. Thus log A_q(R)≥(C−O(ε)+o(1))R^a; send ε to zero. This proves the coefficient law uniformly in q,h as R→∞. Finally take R=L−q2^(h−1) and subtract the two leading logs. No assumption about general automorphism towers is used.

Archive parallels: the [old guarded-address compiler](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) removes specific states without erasing their whole size class; the [prime cutoff note](https://github.com/eliottcassidy2000/math/blob/9ca5983205e0f4211f4ea3fbba7c34a393136e7b/research/erdos-powerful-dickman-first-loss-exposed-face.md) distinguishes whole-family proportions from a cost attached to a named site; the [24-piece Mondrian study](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle) is an external analogy for keeping shape labels rather than just total weight.
