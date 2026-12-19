# Every sevenfold pair has a short gap on its 3 mod 4 side

**PROVED**, at every backward-arc budget. This extends the [sparse compression theorem](gauss-chan-pak-sparse-reversal-compression-and-typical-lower-bound.md) and the [exact finite census](erdos-chan-pak-three-reversal-spectra-through-4095.md). It does not limit unrestricted Chan–Pak realization.

In a displayed order of any tournament, mark the endpoints of every backward arc. A gap is the block of unmarked vertices between successive marks. Exterior unmarked vertices may be deleted without changing the count. Then:

1. Any gap of length at least two can be replaced by length two without changing the full Hamilton-path count H modulo four.
2. If **all** internal gaps have length at least two, H ≡ 1 modulo four.
3. In a pair (H,7H), exactly one count is 3 modulo four. **Every** order of its realizing board has a gap of length zero or one. Thus at fixed k≥1, there are only O_k((log X)^(2k−2)) candidate odd H with 7H≤X and both sides realizable at backward-arc budget k. This saves one logarithm over the general sparse catalogue.

## Proof modulo four

By the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/html/2307.05569#S7), H is 1 plus twice the number of odd directed simple cycles, modulo four. Fix the cyclic sequence of marked vertices in an odd cycle. At least two marks occur because every cycle uses an actual backward arc. A descending edge of this reduced sequence has to be backward and cannot accept an insert. An ascending edge may accept any increasing subsequence of unmarked vertices between its endpoints, but must accept at least one if its endpoints form a reversed arc. Enforce the latter condition by inclusion–exclusion: for a term corresponding to a subset S of those required ascending slots, disable them. Sign no longer matters in parity.

Work in F₂[t]/(t²−1), tracking length parity. If a ascending slots are still enabled across a gap of length g, its factor is (1+a t)^g: each vertex is omitted or is assigned to an allowed slot, where it is read in increasing order. For g≥2 this factor is 1 if a is even and 0 otherwise. This proves clipping independently of other gaps.

If every gap is long, surviving terms have even enabled ascending crossings at every cut. The total ascending and descending crossing counts coincide across each cut of a cyclic order. Therefore the edge set comprising the descending edges and disabled ascending edges has even crossings at every cut. Comparing neighboring cuts gives even degree at every vertex of the cyclic sequence. For at least three marks it is a nonempty even-degree subset of a simple polygon, hence the whole polygon. Thus every polygon edge is a reversed pair, and the subset S is forced to contain every ascending slot. Reversing the polygon pairs these surviving terms with no fixed point, so they cancel. A two-mark skeleton may survive but contributes even length (all its long-gap factors are constant). The total odd-cycle parity vanishes.

Now remove singleton strong components at budget k. The compressed gap sum is ≤floor(log₂ H), there are at most 2k marks, and there are only finitely many marked backward-arc patterns for fixed k. Requiring a designated gap of length zero or one loses one free gap variable. This gives the catalogue bound for 3-mod-four counts, and then for pairs by injecting H into its unique 3-mod-four side. The two known three-backward-arc witnesses illustrate the asymmetry: 113≡1 and 791≡3, and the 791 witness has compressed gaps (3,1,1,0).

## Higher digits: a uniform finite phase rule

The [split-at-jump counter](erdos-chan-pak-113-and-193-sevenfold-witnesses-sparse-count.md) gives a second use for the same gaps. For a fixed backward-edge pattern, the exact count has the form
```
H(g_1,…,g_m)=Σ_c W_c ∏_i c_i^(g_i),       0≤c_i≤k+1,  W_c integers.
```
Fix the chronological word of backward edges, and use the path counter's inclusion–exclusion on unused reversed pairs that would otherwise be consecutive in increasing runs. First allocate the remaining marked endpoints. Each unmarked vertex in gap i has the same eligible-run list, because all interval endpoints and all forbidden-adjacency endpoints are marked. Thus it independently contributes c_i choices, giving the exact multivariate formula, with 0^0=1.

Modulo 2^s for s≥3, any gap length g≥s can therefore be shortened to the smallest g'≥s congruent to it modulo 2^(s−2). The even bases already vanish and the odd bases have period dividing that modulus. The cutoff g≥s cannot be lowered uniformly for this rule: one reversal with g≥1 interior vertices gives H=1+2^g, and g=s−1 is distinguished from g+2^(s−2). Nor can parity be dropped at s=3: two nested reversals on four ordered marks with only the middle gap expanded give H(g)=2·3^g+5·2^g−1 for g≥1 (and H(0)=5). Hence g=3 and g=4 give 93 and 241, differing by four modulo eight. The mod-four clipping above is a stronger cancellation than the general exponential representation alone.
