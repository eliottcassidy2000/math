# A dyadic minority certificate for a protected Gilbreath diagonal tail

The [one-shock sharp budget](https://github.com/eliottcassidy2000/abstract-structures/blob/be38cbd7cb63467c76f1d26483773b6daf8592c8/research/gilbreath-two-tail-reads-sharp-aftershock-budget.md) and the [two extreme drivers per step](https://github.com/eliottcassidy2000/abstract-structures/blob/cf727f18e998456f91ffcc5d6f26a6530672b237/concepts/exact-vs-noisy-traces/gilbreath-binary-tail-multishock-two-extreme-branches.md) handle nonbinary drivers by a moving first-cooling mark. There is also a **fixed diagonal** certificate once the incoming bit at the mark stays binary. The concurrent [inverse-Pascal reserve](https://github.com/eliottcassidy2000/math/blob/ad7d94d2e5656c2bc4ecfb831ce00c05db9f3d43/research/weil-gilbreath-exact-pascal-inverse-prefix-reserve.md) independently obtains the dyadic two-phase minimum and uses it for prospective cap certificates. Here the exact reachable set additionally gives the earliest loss of all ones at arbitrary times, and the prime replay measures the smallest retrospective mark adjustment. The binary-arrival hypothesis is essential.

## Linear transport and exact worst case

In a half-gap right-edge array, let the old word start at a marked depth d, and move the mark to depth d+1 at the next append. If the old word b is binary and the value immediately before the new mark is a bit c, the output is
```
b'_j = c xor b_0 xor ... xor b_j.
```
The mark moves by one, so the finite word length N stays fixed. Work over F₂ in length-N words. Let S shift by one toward higher indices (insert zero at the start), e₀ be the first coordinate vector, and U=(I+S)^−1. Then b'=U(b+c e₀). With independent, adversarial incoming bits for t steps, the possible final words are exactly
```
U^t b + span(U e₀, U² e₀, ..., U^t e₀)
       = U^t (b + span(e₀,e₁,...,e_(t−1))).
```
In the second equality multiply the control columns by (I+S)^t. The resulting vectors (I+S)^j e₀ for 0≤j<t are triangular with leading coefficients one until they span the entire word. When t>N, e_i outside the window means zero. In particular the whole word can be erased at time t **iff** the initial word has no one in indices i≥t. For a nonzero word the exact first possible extinction time is one plus the last initial one index. This does not rely on any fair-bit assumption.

For P=2^a, U^P=(I+S^P)^−1. Split the initial word by residue r mod P and take successive XOR prefixes **separately on each residue chain**. Write w_r for the resulting count of ones and n_r for the chain length. The control vectors let an adversary independently flip each whole chain, because U^P e_r is its all-one chain. Therefore
```
min weight = sum_r min(w_r,n_r−w_r);    max weight = N−min weight.
```
Both are attained. One scan gives the exact minimum and maximum in O(N+min(N,P)) time. This is a packing into disjoint marked chains, not an average over seam histories. A weaker one-pass read from the original b is the sum over r of half-rounded-up of the number of ones after the first term on chain r: these are transitions, and one minority entry accounts for at most two. This is the diagonal analogue of the archive's [Pascal capacity](https://github.com/eliottcassidy2000/math/blob/e546daf18f3cafd1fb93c335e7c52a7e66d23001/05-knowledge/results/ramanujan_gilbreath_next_gap_pascal_capacity_20261212.md), but for transport between successive right edges rather than a single inverse fold.

The same argument works on a subwindow once the incoming bit at that subwindow is allowed to vary arbitrarily. It does not make the seam binary: a nonbinary c can invalidate the transport before the first step.

## The exact price of an admissible mark, in a replay

Let B_t be the last nonbinary index of the entire right edge at the t-th future append, with B_t=−1 if there is none. Indices start at zero. Among sliding marks of slope one, the first initial index k for a fixed-length tail with binary entry at all t=1,…,P is
```
k = max(0, B_0+1, max_{1≤t≤P}(B_t−t+2)).
```
It is sufficient because the input immediately before the new mark has index k+t−1>B_t. It is necessary because a binary initial suffix and binary seam imply every value at and beyond that incoming site is binary. A mark as far as one past the end can represent the empty tail. Unlike the phase calculation, the formula for k uses future edges in a replay; it is not a predictive prime bound.

For the finite check, start with half-gap (5−3)/2=1 and append all subsequent prime gaps divided by two through 25,000 with literal absolute differences. Use zero-based indices into the prime list, every 100th prime from index 100, and horizons 2,4,8,16,32 when available. Of 135 windows, 86 failed the binary-arrival test at the earliest *currently* binary mark. Over those same windows the exact sufficient look-ahead mark moved by at most 13 extra sites. At 14,533, over eight appends ending at 14,591, the extra 13 gave a word of length 1,685 with guaranteed weight 796 and actual weight 823. At 24,317, over 32 appends to 24,683, no extra sites were needed: length 2,689, guaranteed 1,221 and actual 1,385. All 135 windows satisfied the exact phase bounds after repositioning; every intermediate earlier candidate mark was checked to fail. Separately, for every binary word of length 1 through 9 and P=1,2,4,8, all 284,116 literal boundary histories returned the same extrema as the formula.

Thus a small measured extra mark is useful empirically, but assuming the first currently binary mark always works is already false on actual primes. The open arithmetic obligation is a forward bound on the nonbinary seam excursions (or a certified rule to move the mark adaptively) that preserves enough of the reserve. The certificate is not a proof of Gilbreath or an objection to the use of growing marks.
