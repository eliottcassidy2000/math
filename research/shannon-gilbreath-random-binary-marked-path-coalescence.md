# Two marked high paths in the fair binary difference array coalesce

[The two-side factorization](https://github.com/eliottcassidy2000/math/blob/d45b990e0710025eeaff6ee0bfa1b9e51f477a81/research/hadamard-gilbreath-exact-two-side-marked-loss-factorization.md) fixes a larger-parent path. In the fair synthetic binary cap model we can instead follow *two* marks simultaneously and prove an exact meeting theorem. Start with a two-sided fair binary row and choose two 1s at positions i<j, either conditioned in advance or observed. Reverse the row dynamics, choosing a uniformly random preimage at each step. Each 1 follows its unique 1-parent. The two paths **coalesce almost surely**. From initial separation d, the probability of reaching separation H>d before coalescing is exactly d/H, even conditional on the entire initial row.

This is an inverse Rule 90 (adjacent XOR) law. After multiplying by a cap M it describes marked cap survivors in a random binary array, not marks in actual prime-gap arrays.

## Common coin and gap martingale

An infinite binary row a has exactly two preimages b under a_i=b_i XOR b_(i+1), fixed by the free bit b_0, and they are complementary. Draw that bit independently at each reverse step. This is also the stationary fair inverse process: a fair product preimage maps to the fair product child, since the adjacent-XOR equations on any finite interval have full rank; flipping the full preimage preserves its law and switches the free bit. The conditional choice given the full child row is therefore fair.

For marks i<j, their left-parent bits have XOR equal to the XOR of a_i,…,a_(j−1). If it is zero the two paths move together. If it is one, one path moves left (stays at its index) and the other right (index plus one), and the common coin gives the two outcomes equally. Hence the nonnegative gap is a martingale with increments in {−1,0,1}, absorbed at zero.

## A fixed positive gap cannot hold forever

Suppose the two marks stay gap d and prescribe that the left mark takes its left parent at each of the next d steps. This event has conditional probability 2^(−d). If the gap stays fixed then the right mark also always takes its left parent. The left boundary stays at one. With coordinates relative to it, the preimage bits at positions 1≤k≤d obey
```
b_k = 1 XOR a_0 XOR a_1 XOR ... XOR a_(k−1)
    = a_1 XOR ... XOR a_(k−1),
```
so the inner update on the d slots is strictly lower triangular. After d such steps all these slots are zero, contradicting the right mark. Therefore at every time with gap d>0 the conditional probability of escaping that gap within d steps is at least 2^(−d), regardless of the middle bits.

A nonnegative martingale converges almost surely to a finite limit, and a convergent integer gap must eventually be constant. The preceding geometric escape bound excludes every positive constant, giving coalescence almost surely. Stop at 0 or H. The stopped martingale is bounded and the stopping time is almost surely finite (or use the same bounded-gap escape); its terminal expectation is the initial d. This gives the exact d/H probability.

At the times when a gap actually changes, its direction is that of a simple symmetric walk. The holding times need not be independent. For example adjacent marks coalesce next tick with probability 1/2, but for separation greater than one the entire intermediate prefix XOR determines whether one can move apart at all on the next tick. Thus the martingale proof is not a claim of independent walkers.

Archive parallels: [the marked root viewpoint](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) makes the shared coin explicit; [first-hit cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) distinguish first coalescence from later shared readouts; and [guarded ternary addresses](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) offer another instance where a small side mark survives a recursive projection. The meeting theorem does not address the prime-2 wall.
