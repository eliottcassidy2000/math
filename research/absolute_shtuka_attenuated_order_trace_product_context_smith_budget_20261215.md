# What a marked trace must remember for later products

The [trace-retraction theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/16f35518c72733dc5ab845e4f83de8f01a364c1a/notes/heraclitus-witt-trace-splittings-and-optimal-galois-mark-20261215.md) determines when a smaller chart can be fixed. This note computes a different requirement: preserve a trace after multiplication by **any** later input from the same attenuated order. An optional bank of conjugate trace marks measures the extra cost of symmetry. The [mixed-depth slope register](https://github.com/eliottcassidy2000/math/blob/8ec1416d4132e5f2151bf33f356876e9b602573b/research/absolute_shtuka_witt_attenuated_slope_mixed_depth_smith_budget_20261215.md) instead keeps an operator and one primitive read on the full carrier; those are different observables.

Let R=W(K), O=W(E), with E/K a finite extension of degree d, and let A=R+p^s O inside O for s≥0. All reads are modulo p^n in A_n, its image in O/p^n O. Take trace-one weights λ_i∈O, and write τ_i(x)=Tr(λ_i x). We keep the labels i. Assume s<n (otherwise every input is scalar). Let U=ker τ_0 in O, so every x∈A_n is uniquely a+p^s u with scalar a modulo p^n and u∈U modulo p^(n−s). This follows from τ_0(1)=1 and the integral split O=R⊕U.

## Exact mixed register

Put k=max(0,n−2s), g=n−s−k. Compute the Smith valuations l_1,…,l_(d−1) of the R-linear map U→R^I with rows (τ_i−τ_0)|U for i≠0, padding by infinity for zero columns. To preserve all named final traces of arbitrary products in A_n, the smallest quotient has one scalar lane of depth n and d−1 hidden lanes of depths

    k + max(0,g−l_j),   with the infinity case contributing k.

For a single trace mark the whole answer is n+(d−1)max(0,n−2s) scalar digits. In particular at depth 2s the one trace suffices for the entire multiplication readout even though the ring has genuine extra digits. This does not say it remembers factors as ring elements.

**Proof.** If two inputs differ by x, substitution in all later products cannot detect the difference exactly when x belongs to the ideal
       
    I={x∈A_n : τ_i(xb)=0 mod p^n for every i and b∈A_n}.

Single future factors already test this relation, and I is an ideal, so A_n/I is the optimal register even if arbitrary recoding is allowed and carries all finite products. Set b=1 for i=0: it forces a=0. Next test b in p^s O, first using τ_0. By the perfect trace pairing and λ_0 a unit (trace one implies nonzero residue), this is equivalent to u∈p^k U. At that precision every nonconstant future factor is invisible to *all* the marks. The remaining requirements are then precisely p^s(τ_i−τ_0)(u)=0 mod p^n. In the Smith basis, after removal of the first k digits they demand another max(0,g−l_j) digits on lane j. This proves the exact formula.

If the bank is the full Frobenius orbit of λ_0, the ideal is Frobenius-stable, so the same quotient carries Frobenius. For a normalization-invariant tame trace the orbit is trivial, hence no extra depth. At the opposite extreme, if λ_0 has normal residue over K, its conjugates span O over R and may be normalized by their common trace (a unit). The conjugate differences restrict to a basis of U^∨: in the conjugate basis of the ambient dual, the differences span the sum-zero space and the τ_0 vector is outside it. Consequently all l_j=0, the orbit forces every hidden lane through depth n−s, and there is no compression. The formula applies also to intermediate banks and intermediate Smith orders.

**Quadratic control.** For F_9/F_3 and A=Z_3+3W(F_9), use normalized trace. In coordinates i²=−1, τ(x+3iy)=x. At depth two no future product read detects y because the first mixed-hidden contribution is −9yy′. At depth three exactly one digit of y is needed. At depth thirteen the exact budget is 24 ternary digits (13+11), while retaining each full input in the order costs 25 (13+12). The independent [pointwise inverse degree calculation](https://github.com/eliottcassidy2000/math/blob/dfd62bd36697995eebb0f8c22fad41f9ccc74eda/research/witt_digit_field_tower_inverse_mixed_radix_degree_20261215.md) also involves precision thirteen but prices a different problem and does not prove this context budget.

## Archive routes and source boundary

[Numerology's one-mark norm/trace split](https://github.com/eliottcassidy2000/numerology/commit/6c29e57bf7ee922381d2f11df1cf4db7a3625005) is only a cross-index. [Abstract-structures complementary trace probes](https://github.com/eliottcassidy2000/abstract-structures/commit/a88e6a2d0669ae737027915f11d071b37b2c3b30) motivate retaining which context an aggregate forgot. [Translations: normalized trace versus marked multiplication](https://github.com/eliottcassidy2000/translations/commit/660fe32beb949e95b4a32e72568e50e3f8d9b490) motivates keeping the whole trace-pairing radical. [Each-problem's two-trace precision tree](https://github.com/eliottcassidy2000/each-problem/commit/48fd3f2ca8f3be5cf7fa78269f546d5825bd3b5b) motivates pricing each returned mark separately.

The [released coefficient descent](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/785fd7a2210a7948128a70d9078ca02b55a98150/Edition/P/Elimination/W/WittEliminationScalarDescent.lean) uses a functional through a coefficient-fixed substitution, not a solution of this product problem. The result is a same-prime necessary observer test if the proposed comparison allows arbitrary products on the specified order, not a construction of the arithmetic overlap.
