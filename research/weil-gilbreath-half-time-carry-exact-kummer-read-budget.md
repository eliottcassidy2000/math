# Half-time Gilbreath carry: exact read budget at every dyadic precision

[The shared Moore/Gilbreath atlas note](https://github.com/eliottcassidy2000/abstract-structures/blob/ca0a31cc15a3e33885d05b1a70cf090527b16419/abstract-concepts/moore57-support90-cross-packet-hidden-trade-41-and-gilbreath-carry.md) cancels the first half of the comparisons modulo 4 in the undivided numerator. At higher precision there is an exact minimum number of middle-row reads, even for tests on **genuine nonnegative integer absolute-difference arrays** rather than freely assigned flags. This is not a late-flag bound or an estimate on prime gaps.

Let E be forward shift, Δ=E−1, x_(t+1)=|Δ x_t| and F_t=max(0,−Δ x_t) pointwise. Thus x_(t+1)=Δx_t+2F_t exactly. Fix half-depth h≥1 and precision q≥1. Consider a fixed integral stencil A(E) on row h and the unit-normalized apex at row 2h. The preassigned *linear* seed subtraction is (A−Δ^h)Δ^h x₀; this is forced on increasing-sector tapes by the same identity. We compare the divided residual modulo 2^q, or equivalently the undivided residual modulo 2^(q+1). It agrees with only the marked late comparisons, with no early contribution for every tape, **if and only if**

    A(E) ≡ Δ^h (mod 2^q).

Indeed repeated substitution gives the exact integer identity

    [A x_h − x_(2h) − (A−Δ^h)Δ^h x₀]/2
      = (A−Δ^h) ∑_(0≤t<h) Δ^(h−1−t) F_t
        − ∑_(h≤t<2h) Δ^(2h−1−t) F_t.

For necessity, fix any named shift in A−Δ^h and make row h−1 the nonnegative binary step word that drops from 1 to 0 exactly at that shift. Integrate backwards h−1 times by nonnegative partial sums with initial value zero. All earlier differences are nonnegative, and the sole nonzero correction before time h is the single unit flag at the prescribed shift in row h−1. This observes its coefficient directly; late flags are the actual flags of this very array and are subtracted, not chosen independently. Take a sufficiently long finite tape, or use a translated origin if a stencil uses negative shifts. A fixed linear stencil sometimes attaining this budget is not a lower bound for arbitrary nonlinear queries or on prime half-gap tapes.

## Exact minimum and examples

The minimum number of middle-row taps (plus one apex) is the number of j in [0,h] with v₂(binomial(h,j))<q, with weights the nonzero signed-binomial residues. Equivalently count the indices with fewer than q borrows when subtracting j from h in base two. This is Kummer's valuation identity, also directly from v₂(n!)=n−s₂(n): the valuation is s₂(j)+s₂(h−j)−s₂(h), the number of carry-outs in j+(h−j). A digit recursion for an arbitrary h starts with incoming borrow 0 at the lowest bit. At each bit of h and each incoming borrow b, choose the bit e of j, set b'=1 if e+b exceeds the corresponding bit of h and 0 otherwise, and add b' to the cost; finish with borrow 0. Count final cost below q.

- If h=2^s, interior valuations are s−v₂(j), since binomial(h−1,j−1) is odd and binomial(h,j)=(h/j)binomial(h−1,j−1). The minimum is **2^min(s,q−1)+1**.
- At q=1, with w the number of ones in h, the count is 2^w. At q=2 it is **2^w+r·2^(w−1)** where r is the number of adjacent bit pairs with low bit 0 and high bit 1. In a one-borrow word the borrow starts at that 0 and must stop at the immediately following 1; the selected 1 is forced out and each other 1 is free.
- At q=2, half-depth 27 needs **24** taps, whereas half-depth 127 needs **all 128**. At 127 all 128 coefficients are already odd, so increasing precision never increases this count. Dyadic half-depth 64 needs three at q=2.

For the explicit q=2 dyadic case h≥4, put z=E^(h/4). By repeated squaring, Δ^h≡1+4z+6z²+4z³+z⁴ mod 8 (start at h=4 and square, replacing z with the new quarter-step). Take A=1+2z²+z⁴. Then the seed term in the divided identity is 2(z+z²+z³)(1+z⁴)x₀ mod 4. In particular the weights 1,2,1 on the middle row clear every pre-half flag while leaving only six seed parities and the late correction sum mod 4. This uses the apex numerator mod 8, not only mod 4.

Related archive mechanisms: [support versus precision in Rule 90](https://github.com/eliottcassidy2000/math/blob/df7a33e5f03a97788c3a8882dde911e39fe8c3fe/research/rule90-all-odd-side-prime-smith-conductor-recursion.md), [raw probes versus pair-comparison probes](https://github.com/eliottcassidy2000/math/blob/df7a33e5f03a97788c3a8882dde911e39fe8c3fe/05-knowledge/results/kaczynski_gilbreath_two_contact_all_width_comparison_budget_20261214.md), and [a shared dyadic clock rather than separate local phases](https://github.com/eliottcassidy2000/math/blob/df7a33e5f03a97788c3a8882dde911e39fe8c3fe/05-knowledge/results/riemann_fermat_mirror_shared_dyadic_clock_20261210.md). The transferable point is that the sparse parity stencil does not price higher digits; here actual single-gate witnesses make the higher-digit price exact.
