# Prime-power tests suffice for transporting the marked Newton box

The [Newton-basis source trace](https://github.com/eliottcassidy2000/absolute-shtuka/blob/50ccb4314631a992f3ffd268ba2c706a58592c8c/notes/project11-newton-basis-row-ideal-transport-obstruction.md) identifies the first issue in [released M78287](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M78287.lean#L257-L286): low coefficients are named tests, not consequences of the scalar norm. For a uniform shift of a monomial lower set, the pairwise criterion reduces to prime-power gaps. For one cut the entire obstruction has a closed form.

Let R be a DVR of residue characteristic p, with valuation w and uniformizer π. On a finite monomial lower set write the row-ideal lattice as L_d=⊕_α π^(d_α)R y^α. The columns of U(c) are (y−c)^α. Universal preservation of the same named precision bank is U(c)L_d=L_d. Working on old marked tests transported to new coordinates instead would give the old certificate automatically, a different task.

## Exact prime-power compression

Write the m-th divided derivative in one variable as H_m y^j=binom(j,m)y^(j−m). The matrix of the shift has one gap per H_m. Because L_d is a direct sum by monomials, inclusion under the shift is equivalent to inclusion under every c^m H_m separately. A product for m=Σ a_i p^i with 0≤a_i<p satisfies

    ∏_i (c^(p^i) H_(p^i))^(a_i)
      = [ m! / ∏_i (p^i!)^(a_i) ] c^m H_m.

The integer coefficient is a unit: its p-adic valuation is zero by the factorial digit-sum formula. Therefore testing only c^(p^i)H_(p^i) suffices. These tests are also necessary, being actual gap entries. In several variables apply the same result to pure powers in each single coordinate: their products generate every mixed gap because divided derivatives in separate variables commute. A finite lower set is stable under every lowering. The inverse shift just replaces c by −c, which has the same gap ideals, so the inclusion tests give equality.

## Closed cut formula

In one variable let the low rows 0,…,δ have common price h>0 and the remaining rows up to N−1 price zero (δ<N−1). Put s=v_p(δ+1), v=w(c) for c≠0, and e=w(p) in mixed characteristic. Then the exact minimum over all entries crossing the cut is

    min_(0≤j≤s) [ p^j v + e(s−j) ].

For a gap m and a pair crossing the cut, the numerator interval in binom(b,m) includes δ+1. For every exponent t≤floor(log_p m) it contains at least the floor(m/p^t) multiples already needed for the denominator m!, and for floor(log_p m)<t≤s it contains at least one further multiple. Consequently the order is ≥m v+e·max(s−floor(log_p m),0), which is bounded below by the displayed minimum. For m=p^j≤p^s choose the column b=δ+1 and row b−p^j. Precisely s−j carries contribute because binom(b,p^j)=b/p^j·binom(b−1,p^j−1), and the last binomial is a unit by its lower digits. This attains each contender. In equal characteristic p, crossing entries with a positive binomial valuation are identically zero, and the minimum is p^s v (take column δ+1 and gap p^s).

Over an unramified base (e=1), a unit shift always fails every positive protected row cut. For a nonzero nonunit shift the minimum simplifies to v+s, since consecutive powers change the expression by p^j(p−1)v−1≥0. Hence the least admissible shift order is max(1,h−s). Example: protect the first eight binary rows at order five; s=3, so 4 is the first shift that works over Z₂, while an unaligned cut (s=0) needs shift order five. The origin shift is trivially admissible.

A hosted integer enumeration verified the closed minimum for 49,980 choices of p∈{2,3,5,7}, N=2,…,35, all nontrivial cuts, e∈{1,2,4} and v=0,…,6. Each check loops over all crossing entries and counts the valuation of the integer binomial by its numerator and denominator.

## Why this is the same source test but a different chart promise

The [moving-center grid theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e2122a49611f3529cfea57dca9870229a231927e/notes/heraclitus-mixed-precision-witt-shear-grid-filtered-rank-20261215.md) preserves a transported rank. Here we do not move the coefficient names. The gap tests are an exact way to tell when that cheaper, fixed-read implementation is possible for an ordinary Newton shift. It is not a universal Witt coordinate change and does not claim the released arithmetic remainder has a particular precision profile.

Archive jumps: [numeric binomial depth](https://github.com/eliottcassidy2000/numerology/commit/e2a747e90f36fd5563cda5c0eb43797c63775964), [abstract binomial precision reversals](https://github.com/eliottcassidy2000/abstract-structures/commit/ec07bb0c4f5dcb1fb6ed53c7ee84ab6017affee3), [moving Smith translations](https://github.com/eliottcassidy2000/translations/commit/53270f5f2e6aad9fd368573e78172af20ffab2fb), and [each-problem Newton repair](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023). The arc dictionary is an axis-labeled graph: price only elementary prime-power lowering edges, and obtain all mixed edges by unit-weight compositions.
