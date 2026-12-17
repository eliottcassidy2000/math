# A sharp pulse budget for two carries, and for a hot carry behind two binary ones

Here a pulse means a 1 in the original binary drive, not in any downstream register. A cap is inclusive. The abstract [general pulse budget](https://github.com/eliottcassidy2000/abstract-structures/blob/e0c3b85289fe8287095b6c5686a0ab7967e89c7f/concepts/exact-vs-noisy-traces/gilbreath-five-hot-noisy-drive-sharp-reset.md) applies to all widths. For H>=2 two columns capped by H require exactly 2(H-1) base-drive ones in the worst case. With two initially binary columns and one further column capped by H, the exact budget is 2H-1.

## Two columns

If the first column starts binary, each transition in its bit is a base-drive pulse. Before the second has received H-1 pulses at height 1, its binary predecessor can visit 1 on at most H-2 counted steps. A binary tape with r ones has at most 2r+1 changes, including the transition from its initial bit. Thus a still-hot second has seen at most 2H-3 base pulses. This is attained with initial carries (1,H) and all-one input, stopping after 2H-3 steps.

If the first starts at U>=2 it uses exactly U-1 base pulses to first reach 1, and by then has delivered height sum at least binom(U,2). The [sharp adjacent carry lemma](https://github.com/eliottcassidy2000/math/blob/09e4cae3c19c27232ad2e83effa2803e9c44363f/research/gilbreath-adjacent-hot-carries-exact-reset-budget.md) therefore bounds the second's seam height by max(1,H-binom(U,2)). If the second is still hot at the seam, at most

    U-1 + 2(H-binom(U,2)-1) <= 2(H-1)

base-drive ones suffice overall. If the seam already cools both, U-1<=H-1 suffices. This proves sharpness over arbitrary binary drives with no restriction on the intervening zero lengths.

## Two binary predecessors and a hot third

Let the binary columns be u_t,v_t, with virtual v_(-1)=v_0 XOR u_0. Then the original drive is exactly b_t = v_t XOR v_(t-2) for t>=1. Before the third cools, v_1,...,v_T have at most H-2 ones, and each can contribute to at most two ones in the base drive. The two initial bits v_(-1),v_0 contribute at most two more. Thus any still-hot state has seen at most 2(H-2)+2=2H-2 base pulses.

Equality is attained: take u_0=0, v_0=1, so both initial v bits are one. In the future tape prescribe H-2 isolated v ones spaced three apart, starting at step 3, and zeros elsewhere through two steps past the last one. The two initial ones each contribute once, and each future isolated one contributes twice, without cancellation. A third column starting at H therefore remains at 2 after exactly 2H-2 base pulses. For H=2 prescribe just two zeros after the initial bits.

These are worst-case synthetic drive budgets, not a claim that actual prime collars supply this many pulses or that all three columns may begin hot under the second budget.
