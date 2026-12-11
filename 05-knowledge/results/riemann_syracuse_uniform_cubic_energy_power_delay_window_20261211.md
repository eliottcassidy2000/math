# A power-growing delay window for the cubic Syracuse energy law

The [fixed-budget cubic cancellation](https://github.com/eliottcassidy2000/math/blob/a1ff0df32565f0fbf921a024650a7366aee6c065/05-knowledge/results/riemann_syracuse_primitive_energy_cancellation_through_third_order_20261211.md) is uniform in a power-growing range. There are absolute constants C,C' such that for d≥4 and k≥C d^7,
```
M E_prim = 1 − d/k + d(d−1)(d−2)/k³ + O(C' d⁸/k⁴),
M = binom(k+d−1,d).
```
In particular the displayed cubic term is asymptotically visible for d=O(k^(1/7)) with sufficiently small absolute constant. This does not replace [Kaczynski's first-order result](https://github.com/eliottcassidy2000/math/commit/da943e9173eb87c3129e3ea8d3e7ed2c8b8e738e), which identifies −d/k in a considerably larger range.

## Charge a core by its pole deficit

Use the two carry-pair generating functions from the preceding notes, with the diagonal subtracted. Strip zero-carry waits and shared singleton moves as there. Write d+1−e for the zero-vertex count of an uncompressed path after stripping only waits; this is its pole order. A reduced core of budget h has the same deficit e. There are h−e completed zero-return segments. Each consumes at least one delay on both sides; if it uses exactly one on both, it would have been a deleted shared singleton. Thus each reduced complete segment spends at least one excess delay on one side. The total excess available is at most 2e (including the terminal portion and unspent delays), so h−e≤2e and h≤3e.

If u is the number of core zero vertices with equal used counts (including the start), then u−1≤e. Indeed, between two successive such vertices the expenditure on the two sides is equal. Over the completed zero-return segments in that block it must exceed the number of those segments by at least one on each side: otherwise all would have spent one on each, hence would have been deleted. These disjoint blocks consume one unit each from the excess on each side. Restoring the common singleton moves thus has multiplicity
```
binom(d−h+u−1,u−1) ≤ binom(d+e,e) ≤ (2d)^e/e!.
```
For a nondiagonal core after full restoration, its length L≥1. At either required width m=k or k−1, a generating term z^L/(1−z)^(d+1−e) contributes at most binom(k+d−1−e,d−e), or zero if the coefficient is not yet present. Relative to M this is at most (d/k)^e.

The number of cores of deficit e is at most C₀^e e^(6e). To prove it, choose h≤3e, then the number t≤2h≤6e of steps with nonzero expenditures. Record the spending counts at those steps; weak compositions of at most h on each side give at most 2^[2(h+t)] records. Between those steps (including before and after) the only remaining possible waits are nonzero-carry idles. A run has length at most floor(log₃[2(2^h−1)]) since each step must divide its carry by a factor of 3 after extracting the unit 2. Thus at most 3e+2 choices per gap suffice. The choices of h and t and the extra gap beyond 6e are polynomial factors absorbed into C₀^e. The recorded steps and waits determine the carry from zero, so this counts all cores even though some records are illegal.

Multiplying the three bounds, the normalized contribution of deficit e is bounded by (C₁ e^5 d²/k)^e, using e!≥(e/exp(1))^e. For e≥4, split e^(5e)=e^20 e^[5(e−4)]≤C₂^e d^[5(e−4)]. Sum the resulting geometric bound when k≥C d^7. The aggregate from all e≥4 is O(d⁸/k⁴), with absolute implied constant. This applies to either pair count and hence to their signed primitive combination.

## Extract the three low deficits uniformly

The earlier certified low-deficit census gives, after clearing the common denominator (1−z)^d, the following portions. For the coarser count B they are 2z^d, (1−z)(2d z^(d−1)+2z^d), and (1−z)^2 times a polynomial with total weight d²+d+6. For the full count A only deficit 3 contributes, with numerator 2(1−z)^2 z^d. The exponents of the d-dependent polynomials are O(d) in the absolute sense: each comes from a core with at most nine delays and restoring at most d common singletons.

Write w=1−z. For B truncate the three listed parts at total w-degree 2, getting 2+2w+6w². For A use 2w². The coefficient errors relative to M are O(d⁷/k⁴), not merely fixed-d errors: Taylor-truncating a monomial z^L at order p−1 leaves (-w)^p times a polynomial with nonnegative coefficients summing to binom(L,p). This follows from repeated finite summation (the coefficients are binom(L−1−t,p−1) for 0≤t≤L−p). Use p=3,2,1 for deficits 1,2,3 respectively. In each case the residual total weight is O(d³), and its denominator now has pole order d−3. Nonnegative shifts in that denominator only decrease the relevant coefficients, whose ratios to M are at most a constant times (d/k)^4 here. The shift from A at k to B at k−1 in the w² contribution also costs at most that order by the binomial difference formula, so the cubic pole terms cancel in 3A(k)−B(k−1).

The relative energy thus equals
```
1 − d/(k+d−1) − d(d−1)/[(k+d−1)(k+d−2)] + O(d⁸/k⁴).
```
The two explicit fractions expand uniformly to d/k−d(d−1)(d−2)/k³+O(d⁴/k⁴), giving the result. The argument concerns the conditioned geometric offset law; it does not give an orbit-convergence result.
