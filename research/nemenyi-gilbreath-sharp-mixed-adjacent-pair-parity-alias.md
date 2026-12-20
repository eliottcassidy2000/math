# Sharp mixed-adjacent-pair alias threshold in Gilbreath's parity row

[Mixed-parity pair-sum certificates](https://github.com/eliottcassidy2000/math/blob/main/research/lagrange-gilbreath-wheel-mixed-parity-pair-sums-through-128.md) allow a pair of adjacent half-gaps to change both parities while preserving their sum. Their widely separated states remain distinguishable in row 110. In fact **spacing is unnecessary for parity injectivity** at those densities: any 4,095 disjoint adjacent-pair toggles on 262,144 sites give an injective map to row-110 parities. At 4,096 it can fail. This does not remove spacing or other joint checks from the *integer cap and wall proof*.

## Sharp theorem for power-aligned lengths

Let d>=1 and P=max(2, the least power of two at least d). Let N>d be a multiple of P. For an arbitrary matching of adjacent raw positions, a binary choice at an edge toggles both endpoint bits. The smallest size of a matching on which such choices can collide in the depth-d parity row is

    N/P     if d=P-1 or d=P,
    2N/P    if d<=P-2.

Equivalently the number one below that value is the sharp universal injectivity guarantee. A collision can require all pairs of a specially aligned matching; the theorem makes no assertion that those pairs admit alternate positive prime gaps.

## Proof

Let S denote the shift, with words truncated to positions where a requested expression is defined. On parity tapes the absolute-difference map is D=1+S. Row d is a linear map. If two choices collide, their XOR is a nonzero raw difference in its kernel. Its support is a union of disjoint adjacent pairs, hence the numbers of even and odd raw positions in its support are equal.

Since D^P=1+S^P, a kernel difference is P-periodic on the finite raw interval; this is vacuous if N=P but still valid. Every P-block has the same pattern. Since P is even and N is a multiple of P, the two lane counts agree in that pattern too. A nonzero period has at least one live address on each lane, proving the lower bound N/P pairs in every case.

If d<=P−2, also D^(P−2) annihilates the difference. Its coefficients are 1 precisely at all even offsets 0,2,...,P−2, by Lucas. Evaluate it starting at 0 and at 1. Each lane of a full period then has even weight, and each therefore has at least two live bits. This proves the stronger 2N/P lower bound. One can view the two rows as the two offset Fourier-free parity checks, rather than assuming that every marked pair is physically far from the others.

For d=P or P−1 take a raw pattern (1,1,0,...,0) repeated with period P. At d=P it vanishes by periodicity; at d=P−1 the operator sums one full period, with even weight. For d<=P−2 instead take one adjacent pair repeated with period P/2. In that case P>=4 and d>=P/2, so the difference already vanishes by depth P/2. All witnesses really are matchings on the linear raw interval, with no wraparound edge.

For N=262144,d=110, P=128 and the matching witness is (64j,64j+1) for j=0,...,4095. Its first zero row is at most 64 and its total number of marked pairs is 4096. In the other direction, a collision below 4,096 would require less than two live positions on one of the two lanes per 128-slot period. Hence the 1,999-pair construction has all 2^1999 distinct parity tapes without needing its spacing argument for this one part.

If the leading parity bits at all preceding depths are also fixed, the full input parity tape is recovered by inverse XOR using those boundary bits at every step; a collision here is about the **seed row alone**. The proof is a binary statement, not a cryptographic primitive or an inference about actual prime adjacency.

## Exact replay

Exhaustively checked all nonzero masks that are unions of disjoint adjacent pairs for N=2,4,8,16 and d from 1 to N−1, for 24,184 mask-depth cases. To enumerate such masks it is enough to require every maximal run of ones (including boundary runs) to have even length. The depth-110 witness also follows directly from its period 64.
