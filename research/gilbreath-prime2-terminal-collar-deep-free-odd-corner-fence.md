# Free turns are forced deep inside the terminal collar

The [arbitrary-path Pascal tariff](https://github.com/eliottcassidy2000/math/blob/93188ee4010cd530ac07b53c7f5c854cad6ee2f9/research/gilbreath-prime2-turning-route-pascal-tariff-and-free-corners.md) forces corners somewhere. Use the [actual 8,192-wide terminal rank](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-two-selector-8192-physical-collar-mass.md) and the [straight-ray proof's aligned row-e rank](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-terminal-straight-ray-odd-toll-rank-tariff.md). Together they force large numbers of corners *after specified ages*, all in the actual terminal collar.

Let d be a prospective first nonbinary wall depth past the width-8192 anchor, h≥2 its height, and s<d the last earlier wall 1. The top of its cone cut at row s is (1,…,1,h+1): every prior wall zero since s forces the adjacent new row-s value to equal 1, and the final discrepancy h forces h+1. Thus the physical larger-parent route arriving at the failure is forced to travel from the rightmost h+1 in row s along the extreme edge, paying exactly 1 at the first step and zeros thereafter. This argument holds for either parity of h (compare [the even-failure indexing](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_first_even_failure_forces_rightmost_mod_three_strip_20261214.md)).

Fix 1≤e<8192. Start at the larger-parent ancestor in row e of the marked h+1 cell in row s. The supporting row-e interval of this subpath is exactly the row-e width-s−e+1 terminal collar interval. By the two-selector argument, any properly clipped rectangle of width 8192−e at the cited aligned rows has rank 8192−e on the physical parity tape. Take the initial low columns in its complete high blocks, so the corrected endpoint is absent. Translation and reflection still cost at most one borrow cut per Pascal atom, since high rows are consecutive and the sampled width is at most P=8192.

Let T_e be the total loss along the subpath from row e to row s. Applying the arbitrary-path tariff to that rectangle forces at least
```
ceil((8192−e−1)/4) − 1 − T_e
```
free odd turns whose two steps both lie in that subpath. Here we replaced the initial parity term by 1, the worse value. The statement is empty when the right side is nonpositive.

Under the [published half-gap cap 738](https://www.ams.org/mcom/2014-83-288/S0025-5718-2013-02787-1/S0025-5718-2013-02787-1.pdf) we have T_e≤738−(h+1)≤735. In particular:
- even after discarding the first **4,096** rows, there are at least **288** zero-cost odd turns in the terminal collar;
- for e=5,246 there is still at least one such two-step corner entirely after that cut;
- the proof must rule out the arrangement of the **divisible cones** from the [route-gcd identity](https://github.com/eliottcassidy2000/math/blob/3d852b0e62aaa285761adce3a93a1851b336f7c2/research/gilbreath-free-odd-corners-divisible-cones-and-20-million-census.md), not merely very early interference near the prime-2 seed.

The extra location information is the whole point. The count on a full cone might otherwise be spent on turns outside the terminal collar, or entirely within its first few rows. This result is a necessary actual-prime geometry in the published finite gap range, not a proof that this geometry is impossible, a replacement for the reported finite wall verification, or an all-depth conjecture proof.

The same method joins the [physical Young boundary](https://github.com/eliottcassidy2000/math/commit/3b121497b61bbb7b23d0a1a1071c78e92b65519c), the [same-seed Collatz loss frame](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf), and the [guarded Ferrers address](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b): first clip the genuinely available ribbon, then carry the exact marked route without changing its phase.
