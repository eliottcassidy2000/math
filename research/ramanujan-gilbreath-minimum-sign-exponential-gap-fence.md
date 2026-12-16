# Strict minimum-sign tapes force an exponential longest gap

The [largest-gap wheel bound](https://github.com/eliottcassidy2000/math/blob/a7c502e0815792832aec914b82f02ecaded79c33/research/ramanujan-gilbreath-three-sign-packet-largest-gap-and-width-lift.md) used the first three forward rows. Using *all* odd forward rows gives an exponential lower bound. In a strict dyadic full-single-rank zero-mixed tape at the exact sign minimum, with positive even gaps, the longest gap obeys
```
large_gap ≥ 2^(P/2+2) − 4.
```
In particular width 32 requires a gap of at least 262,140. At widths 8 and 16 the sharper small-width bounds 272 (prime-admissible) and [2644 with the first-block wheel](https://github.com/eliottcassidy2000/math/blob/180d45a0466ee2650db545c38437bdbc67ae6fda/research/gilbreath-three-sign-aligned-block-sharp-cubic-fence.md) still apply. This is a necessary condition on exact-minimum strict tape realization, not a general prime-gap bound or a proof of Gilbreath.

## Why the inequality doubles

Orient the source so the minority signs are negative, divide its gaps by two, and write X_h(j) for the absolute difference array with height zero at those half-gaps. In the [full-rank sign-cost equality case](https://github.com/eliottcassidy2000/math/blob/6afdd3ebde70bd5fde1a9b2f3dc9e59223da0641/research/gilbreath-zero-mixed-rank-exact-sign-cost.md), every negative pays for a mandatory alternation in an **odd backward** row. Since P−1 is odd, the odd *forward* rows all have positive comparison signs. Hence for even h,
```
X_h(j) = X_h(0) + sum_{i=0}^{j-1} X_{h+1}(i).
```
Use disjoint adjacent pairs in that sum, starting at i=j−2,j−4,... . Positivity of both terms gives pair sum at least absolute difference plus two, and the difference is X_{h+2}(i). If j is odd there is a leftover term of size at least one. Thus X_h(j) ≥ B(j), where
```
B(0)=1, B(1)=2,
B(j)=1+j + sum_{i=j-2,j-4,...≥0} B(i).
```
This follows by induction on j uniformly over all valid even heights h, because every higher address (h+2,i) has i<j. Subtracting the equation at j−2 gives B(j)=2B(j−2)+2, also for j=2,3 using the two initial values. Thus B(2m)=3·2^m−2 and B(2m+1)=4·2^m−2. Evaluate 2B(P−1).

The proof uses a disjoint pair menu, like the [physical dual-endpoint tap bank](https://github.com/eliottcassidy2000/math/blob/70bfdcac6eff440096524c647d9875a3b2d08307/research/gilbreath-dyadic-handoff-physical-dual-endpoint-bank.md), but the inequality is over actual positive heights, not XOR. It is also a multilevel version of the [positive quartic support test](https://github.com/eliottcassidy2000/math/blob/838f428ebcee257af36e8181eabac42e1d2d9d2a/research/gilbreath-octic-all-shapes-newton-christoffel-cutoff.md): a signed cancellation ledger cannot evade a positive inequality on named physical sites. The four-hole sector does not inherit the full-rank sign promise automatically.

## Strictness really matters

As a weak even-gap tape, (2,...,2,4) has only the final comparison live at each forward height, and it is positive. In the frozen minimum-cost construction choose the alternating orientation of each mandatory backward run containing a row endpoint so that its last physical sign is positive. This costs no extra sign: adjacent inputs in each pair of the run are copies of one signed unit, and the two output orientations each cost one minus per pair. At optional rows take every sign positive. The weak tape then obeys that entire minimum-sign mask and has maximum gap four at every dyadic width. This is not a consecutive-prime construction; a [genuine weak width-eight prime witness](https://github.com/eliottcassidy2000/math/blob/b92016c9200f798ceced0f7c8e2beb813d253ecb/research/fermat-gilbreath-three-sign-cubic-weak-prime-realizations.md) independently demonstrates why ties cannot be silently excluded. Ties remove the positive unit lower bounds on the entries of later rows, including the +2 in the paired sum. The exponential induction does not survive that change.

## All single ranks, and a quantitative defect version

Full rank was not needed for the exponential argument. The [exact rank-by-rank budget](https://github.com/eliottcassidy2000/math/blob/6afdd3ebde70bd5fde1a9b2f3dc9e59223da0641/research/gilbreath-zero-mixed-rank-exact-sign-cost.md) is a sum of disjoint compulsory expenditures. The upper mandatory alternations cost one negative per live adjacent pair; each rank-zero bottom pair costs one negative at forward height two; each surviving bottom pair can cost zero. At equality no negative remains at any odd forward height, **for any single rank**. In particular the four-hole frozen octic banks are covered by the exponential necessary condition *if* they are to come from a strict tape at their minimum sign price. The [two fractional moment survivors](https://github.com/eliottcassidy2000/math/blob/23d5cf61bc5d5b43b56812d9a3f5aa23251ada6f/research/gilbreath-octic-million-width-signed-quartic-capacity.md) concern a different question, realization by distinct frozen flips, without any strict gap tape.

More generally, in **any** strict positive even-gap tape, call an odd forward row bad if at least one of its comparisons is negative. Write M=P/2 and let b be the number of bad rows. The longest run L of clean odd rows is at least ceil((M−b)/(b+1)). Apply the proof at the even forward row immediately below the start of that clean run, using address 2L−1. The entry exists because the whole run is on the board. Every absolute difference of two nonnegative numbers is at most their maximum, so the largest source gap is at least the largest gap-unit entry in that row. This gives the robust bound 2^(L+2)−4 whenever L≥1.

In the strict zero-mixed rank-r sector, if the minority cost exceeds its minimum by q, the same disjoint compulsory signs show b≤q. Conversely if every source gap is at most G≥2, set K=floor(log2(G+4))−2. A clean run has length at most K, and hence both b and q are at least
```
max(0, ceil((P/2−K)/(K+1))).
```
For example, a width-1,048,576 strict zero-mixed tape with all gaps at most 1000 would need **at least 65,536 excess signs**, regardless of rank. This is a bridge from a bounded physical gap tape to a *distance from the model's minimum sign budget*, not an exclusion on frozen four-hole moment cancellation. Like the archived [Collatz inverse-section height/flow split](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/04-computation/experiments/inverse_predecessor_sections_20261005.py), it does not replace maximum physical size by a formal count; it derives a one-way inequality from the inverse recurrence.
