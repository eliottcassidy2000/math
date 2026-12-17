# The complete alternating Krawtchouk chamber costs exponentially many gap units

The [prime-run polynomial bound](https://github.com/eliottcassidy2000/math/blob/5f6de60f13926648471aca5bdcb8b08b59f66f86/research/littlewood-gilbreath-alternating-chamber-prime-run-length.md) only asks that the magnitudes at the first alternating fold decrease once. The full [simultaneous Krawtchouk chamber](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md) requires *every later comparison to stay strictly negative*. That stronger assumption raises the cost exponentially.

Fix r≥2. Suppose a block of L gaps between odd primes, or any increasing odd-integer tape, has positive forward differences through order r−1 and strictly alternating signed differences at order r. After that fold, require the entire sign chamber to remain strictly decreasing at each subsequent row before taking absolute differences. Then for fixed r and L→∞ the ordinary largest gap and total span satisfy
```
G    ≥ c_r 2^L L^(r−2),
span ≥ c'_r 2^L L^(r−1).
```
Both orders are attained by strictly increasing odd-integer tapes (not necessarily primes). In particular a known gap cap G allows at most log₂ G−(r−2)log₂ log G+O_r(1) gaps in this chamber; a Cramér-scale gap cap gives 2 log₂ log X−(r−2)log₂ log log X+O_r(1). The unconditional fraction of prime starts in [X,2X] that support such a length-L segment is O_r(log X/(2^L L^(r−2))) in the same range of L as the polynomial-bound note. This excludes only this full sign chamber, not general parity runs or the prime-2 wall.

## Why the complete chamber forces a reversed Pascal tower

Let g be the half-gap row, k=r−2, u=Δ^k g, and h_i=|Δu_i|. There are H=L−r+1 entries of h. The assumption after the alternating fold is exactly that the reversed h row v has strictly positive forward differences at every order wherever defined (v itself is also positive). Thus Δ^j v(0)≥1 at every admissible order; the Newton expansion gives
```
Δ^j v_i ≥ Σ_{l=0}^i binom(i,l) = 2^i,
h_i−h_(i+1) ≥ 2^(H−2−i).
```
The first identity is used only for i+j≤H−1, so no extrapolation of v is involved. Equality in every bound is achieved by v_i=2^i.

Now Δu_i is h_i with alternating signs. If its first sign is positive, the increasing even subsequence jumps by at least 2^(H−2) from u₀ to u₂; each later odd entry is larger than the even entry before it. If its first sign is negative, the increasing odd subsequence jumps by at least 2^(H−3) from u₁ to u₃. Each subsequent even entry exceeds an adjacent odd entry: use the following odd if it exists, or the preceding odd at the final even index, since the last applicable odd-index increment is positive. In either case all u_i with i≥3 are Ω_r(2^L), once L is sufficiently large for the displayed indices. All the lower differences of g at index 3 are positive. Integrating the constant lower bound k times yields a largest half-gap Ω_r(2^L L^k) and total half-gap sum Ω_r(2^L L^(k+1)). Multiplying by two gives the claimed ordinary lengths.

For sharpness take h_i=2^(H−1−i), u₀=1, and alternate Δu_i starting with a positive sign. Both parity tracks of u stay positive, and |u_i|=O(2^H) by the geometric sum. Integrate k times with initial value one at each level to get g; recover an odd increasing tape from increments 2g. The later magnitude differences of h are positive decreasing geometric rows, so the construction remains *strict at every subsequent fold*. Integrating the O(2^H) upper bound k times supplies the two matching orders. There is no assertion that the tape can be made of consecutive primes.

For density, sum the actual spans of the length-L windows over starts in [X,2X]. Each gap is charged at most L times and the strip has total length O(X) in the stated range, by the prime number theorem. Divide by the exponential span bound and by the number of starting primes. The gain uses the entire later sign condition, not a new prime-spacing estimate.
