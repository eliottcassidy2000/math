# A sharp-cutoff, near-diagonal three-prime test for the twin deficit

Let A(X) count twin starts X < p ≤ 2X. Count
```
B(X,H) = #{(p,q) : X < p ≤ 2X, p and p+2 prime, q prime, 0 < q−p ≤ H}.
```
There is no taper and no requirement on an individual shift. The new unconditional identity, up to lower order, is
```
B(X,H) = [H/log X] A(X) + o(XH/log³ X),       H=ceil(2 X^(1/6)).
```
Unconditionally the identity also holds at H=ceil(X^θ) for each fixed 2/15<θ<1, using Guth–Maynard. Assuming RH for the ordinary zeta function, the same holds with H=ceil(log² X · L), for any L=L(X)→∞ with L≤log log X. Thus in either range the prediction B(X,H) ~ S₂ XH/log³ X for all real X tending to infinity is **equivalent** to the twin-prime main term, and would imply the Hardy–Littlewood triangle-deficit bound. The identity does not predict B on its own. This moves the [shared Goldbach summand test](https://github.com/eliottcassidy2000/math/blob/dd4b73c8aaf385cd61943df7d343676d27ba0118/research/hardy-littlewood-twin-deficit-shared-goldbach-summand-one-residue.md) into a near-diagonal band: put N=p+q, so the only prime positions are q, N−q and N+2−q, and 0<N−2p≤H. It removes one prime condition from the [short-block four-prime test](https://github.com/eliottcassidy2000/math/blob/59ef614dbfc377d9ba4ad10b937172bd28c370f4/research/ramanujan-hardy-littlewood-density-one-short-block-pool.md). The open hypotheses of the different tests are not ordered by this observation.

## Twin starts cannot concentrate in a set of small ordinary-interval measure

Put J=ceil(log² X), and let T(t) count twin starts p in the shell that also satisfy t<p≤t+J. Then
```
∫ T(t) dt = J A(X),             ∫ T(t)² dt ≪ XJ²/log⁴ X.
```
For the second inequality expand the square. Identical starts contribute JA(X) ≪ JX/log² X by the twin upper-bound sieve. Any distinct pair of starts contributes a weight at most J and has separation h with 0<|h|<J. For a positive h other than 2 the uniform four-form Selberg upper bound gives O(S({0,2,h,h+2}) X/log⁴ X+1) pairs. By [Lichtman–Teräväinen, Lemma 2.3 and Corollary 2.6](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA), the singular series sums to O(J); an invalid residue row contributes no large primes, and the collision h=2 gives just (3,5,7), outside this shell. Since J≥log² X the diagonal is already of the claimed order.

## Exact sharp-window comparison by two translated tests

For every twin start p and t<p≤t+J, the inclusions
```
(t+J,t+H] ⊂ (p,p+H] ⊂ (t,t+H+J]
```
are exact. Write P_−(t) and P_+(t) for the prime counts of the outer two indicated comparison intervals, of lengths H−J and H+J respectively. Sum the counts over p and integrate t, to get
```
J^(−1) ∫ T(t)P_−(t) dt ≤ B(X,H) ≤ J^(−1) ∫ T(t)P_+(t) dt.
```
Only t in [X−J,2X] contributes. If the ordinary-prime short-interval theorem gives
```
||P_± − (H±J)/log X||₂ ≤ ε_X √X · H/log X
```
on that range, Cauchy–Schwarz and the twin second moment give, after division by J, error O(ε_X XH/log³ X) on either side. Replacing H±J by H costs at most O(XJ/log³ X). In particular exceptional ordinary-prime starts need not be rare *among twin primes* and no pointwise uniform estimate is used.

Unconditionally take H=ceil(2 X^(1/6)). [Zaccagnini, *Primes in almost all short intervals*, Theorem](https://bibliotekanauki.pl/articles/1390756.pdf#page=1) gives the displayed L² estimate with ε_X≪log log X/log X: apply the backward-interval form to the endpoint of each comparison interval, on covering shells with base X/2, X, 2X. For all sufficiently large X both lengths are at least (2X)^(1/6). Replacing the varying logarithm by log X has relative cost O(1/log X) there. The unconditional identity therefore has normalized error O(log log X/log X).

For H=ceil(X^θ), 2/15<θ<1, use [Guth–Maynard, Corollary 1.4](https://arxiv.org/abs/2405.20552) on the two lengths. It applies directly below exponent .99, which suffices to improve the lower endpoint; longer fixed powers can use Zaccagnini. Work first at integer starts, since both lengths are integers and a window with real starting point has exactly the same count as at its floor. The stretched-exponentially small exceptional set costs a negligible amount in L² (even the trivial count O(H) suffices there), and replacing the varying logarithm has the same O(1/log X) cost. See the independently developed [tent calibration](https://github.com/eliottcassidy2000/math/blob/82340f64b14cb9336c8a40cee1630eb2cfbb56ec/research/hardy-littlewood-near-diagonal-three-prime-tent-calibration.md) for the tapered variant.

Under RH take H=ceil(log² X · L). [Saffari–Vaughan, Lemma 6, (6.20)](https://aif.centre-mersenne.org/item/10.5802/aif.649.pdf) bounds the dyadic squared L² error for the sum of log q over a prime window of length h by O(Xh log²(2X/h)). One can see the factor h directly from the stated multiplicative bound (6.4) and the averaging identity (6.21). Since log q=log X+O(1) on the covering shells, replacing prime weights by log X times the unweighted count adds only O(1/log X) to the normalized L² error: the L² norm of the count itself is O(√X H/log X) by positivity and the same bound. Thus ε_X≪L^(−1/2)+1/log X, and J/H≪1/L.

If the asserted three-prime main term holds on all moving shells, the identity gives A(X)~S₂ X/log² X. Decompose any initial interval into successive halved shells; the upper-bound sieve controls the discarded small shells and the shell main terms sum to the twin prediction. Conversely the twin prediction implies the asserted three-prime main term by the same comparison. A test only at dyadic endpoints does not by itself give all-cutoff asymptotics.

## A further conditional improvement using only ordinary-prime dispersion

For shorter J the very same sieve gives the bound ∫T² ≪ XJ²/log⁴ X + XJ/log² X. Hence the normalized transfer error is
```
O( J/H + ε_X · sqrt(1 + log² X/J) ).
```
For example suppose an ordinary-prime variance bound of order Xh log X for the log-weighted prime sums were known at lengths h=H±J (centered at h, on the covering shells). It would give ε_X≪sqrt(log X/H)+1/log X. If H=ceil(log^(3/2) X · L) with 1≪L≤log log X, take J=ceil(H/L). Then the displayed error tends to zero, in fact it is O(L^(−1/2)). This is a conditional transfer from a stronger **ordinary-prime** variance estimate, not a claim that RH proves that estimate or that the exponent 3/2 is optimal.

## Relation to the archive

The [deletion-layer drift ledger](https://github.com/eliottcassidy2000/math/blob/8b6a086f54a81f8e863d4f0945f2b81b6366dfdb/01-canon/theorems/THM-2370-deletion-martingale-drift-conservation-and-sharp-clone-hostile.md) warns against assigning a packet's statistic to the underlying marked object without a transfer bound. Here moving each start to all earlier addresses in its J-window and controlling simultaneous occupancy in L² gives that bound; the two signs of the comparison retain the *sharp*, not smoothed, aperture. The missing calculation is an asymptotic for this marked three-prime count at shrinking separations. Neither ordinary Goldbach nor the cited one-prime short-interval theorem supplies it.

AI-assisted proof.
