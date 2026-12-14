# Physical Catalan radial loss: separate the endpoints to gain a factor of k

The [radial loss estimate](https://github.com/eliottcassidy2000/math/commit/30efc429d17fa8d875851ccebf789151b42fda29) gives ℓ(s)≥KC d_p(s)/(33k²) by charging all non-tight pages at one worst coefficient. The small coefficient of order k^−2 can occur only on a contact where neither endpoint is a tight type. Such contacts cannot cheaply move a tight type count, and each off-type vertex has many pages to pay for. Splitting the loss between its two endpoints gains a factor of order k.

In the notation of the [physical charge identity](https://github.com/eliottcassidy2000/math/commit/12f5eabf5a59ff111c78f79d17d5e79169c74004), let a=2k≥4, p=2k+1, K≥2, γ=(K+2)k(k+1)/p and C the kth Catalan number. Let d_p be distance to pZ. The bound is
```
ell(s) ≥ (K C/(48k)) d_p(s).
```
More generally the l₁ width distance from any legal local chart to the tight lattice is at most 48kΔ/K, where Δ is its physical rounding loss relative to γ(b+c). The chosen lattice vector need not itself be a finite legal equality chart.

**Endpoint charging.** A nonisolated endpoint has s center neighbors. Its missing-page coefficient is α_s=(γ−s)/(Ks)≥1/(2p). Give half of each positive cross-contact penalty to each endpoint, leaving unused-page penalties with their own endpoint. A contact with at least two pages has penalty per page at least 3/(20k), from the unrounded gap estimate in the preceding radial bound. Thus its endpoint charge per page is at least 3/(40k).

For a one-page contact the penalty is
```
(K+2)/K · [ k(k+1)(s+t)/(p s t) − 1 ].
```
If s+t≤p−1, AM–GM bounds this by at least 1/p. If s+t=p and the contact is not tight, then neither type is k or k+1, and the deficit in st from k(k+1) is at least two. The penalty is then at least 2/[s(p−s)]≥2/(p s). Consequently every missing tight page at a tight-type endpoint costs at least 1/(16k), whether it was unused or spent on a non-tight edge. Let A be the number of such missing tight pages summed over all tight-type endpoints. At an off-type endpoint, every page is either missing or spent non-tightly; the endpoint pays at least 1/(10k s) for each of its K s units. Therefore an off-type vertex costs at least K/(10k) in total. An isolate costs γ. The budgets use disjoint endpoint charges, so if O and I count off-type nonisolated vertices and isolates,
```
A/(16k) + K O/(10k) + γ I ≤ Δ.
```

**From variation to the width lattice.** In each of the two tight type graphs, K times the adjacent count difference is bounded by the sum of missing tight-page counts at the matched pair. The [middle-layer coarea estimate](https://github.com/eliottcassidy2000/math/blob/30efc429d17fa8d875851ccebf789151b42fda29/research/erdos600_physical_catalan_radial_loss_and_exact_two_bridge_test.md) gives l₁ deviation from an integer median of at most three times edge variation. Use the two medians as tight lattice multiplicities. The resulting width discrepancy is at most 3A/K+O+I. Each coefficient in that bound is at most 48k/K times its price in the endpoint ledger, so it is at most 48kΔ/K, as claimed. Tight total widths are multiples of Cp, so Catalan-multiple inputs with normalized total s are at distance at least C d_p(s).

Combining this with the [known upper radial bound](https://github.com/eliottcassidy2000/math/commit/30efc429d17fa8d875851ccebf789151b42fda29), the ratio of upper to lower radial slopes is O(k²) uniformly for K≥2, down from O(k³). This strengthens the obstruction to the proposed low-price route on prime moduli. It does not identify the normalized low-loss spectrum, show that the slopes are tight, or settle unrestricted #600.
