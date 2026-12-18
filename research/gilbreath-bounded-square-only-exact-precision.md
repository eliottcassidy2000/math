# Sharp square-only precision for a bounded unsigned fold

[Euler’s odd-difference recovery](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a76668c9e3a9aa713e8047292c3734a0f1a29321/sources/witt-symmetric-collision-dvr-precision-budget.md) assumes the difference is a unit. There is an exact answer if one keeps only the height bound and admits *all* valuations.

Let the unknown nonnegative fold height d satisfy 0≤d<p^k/2, with p prime and k≥1. Given only d² modulo p^N, what is the least N that recovers d uniformly?

* For odd p it is **2k−1**. For two distinct heights x,y, both y−x and y+x are positive and <p^k (swap the heights if needed), so ν_p(y²−x²)≤2k−2. The pair x=0,y=p^(k−1) is allowed and attains it.
* For p=2, k≥3, it is **2k−2**. The two factors obey 0<y−x<2^(k−1) and 0<y+x<2^k, so the maximum valuation is at most (k−2)+(k−1)=2k−3. The pair (2^(k−3),3·2^(k−3)) attains it. At k=2 there are just heights 0 and 1 and one digit suffices; at k=1 only height 0 occurs and none is needed.

This is an information bound, not a numerical stability statement beyond the height fence. No algorithm seeing only that squared residue can break the displayed collision.

The corresponding valuation-sensitive sufficient rule is simpler. If the nonzero difference has known valuation v<k, first divide its square by p^(2v), then recover the unit up to sign. For odd p, precision N≥k+v suffices; for p=2, N≥k+v+1 suffices (on two odd units, one of sum and difference has valuation 1 unless the residues are already indistinguishable at the requested low order). Taking the unsigned representative under the same strict bound then removes the sign. The split between the fixed worst-case budget and the unit budget is especially sharp at p=2: an even collision forces nearly twice as many digits.

Relevant archive perspectives: the [marked Smith precision schedule](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2bbd0a1e6500bbe09d7e22e036a70fb32a9cdd00/sources/witt-precision-schedule-minimum-smith-obstructions.md) budgets by actual valuation; the [prime-gap inverse strip](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/research/gilbreath-inverse-strip-two-mirror-boxes.md) separates a known height from a winning-parent bit; and the [guarded ternary and decimal digit model](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) isolates when a bounded code can be inverted. None supplies the missing prime-side uniform height bound.
