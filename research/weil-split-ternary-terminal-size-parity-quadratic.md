# Parity in the terminal order of the split ternary clock

Use [Shannon's exact six terminal products](https://github.com/eliottcassidy2000/math/blob/47d4829ab845683e70ea7c9fb00f1de40e82a836/research/shannon-split-ternary-terminal-group-order-cubic-law.md), with p=3 and e=1. Write L(T)=log₂|G_terminal(T)|. Its cubic coefficient is 1/72, but the quadratic coefficient distinguishes parity:

    L(T) = T³/72 + (3/4 + [T odd]/24)T² + (c+b_j)T + O(1),
    c = log₂ ∏_(i≥1)(1−2^(−i)),
    j = (T−2) mod 6,
    72 b_j = (1008,1083,1008,1059,984,1083)[j].

In particular the two one-height growth scales are different:

    T even: L(T+1)−L(T) = T²/12 + O(T).
    T odd:  L(T+1)−L(T) = T/2 + O(1).

Thus the extra growth is quadratic when a square first appears, but only linear when the next rectangle overtakes it. The alternate steps differ by a full power of T on the log scale, not just a bounded factor. The order comparisons and expansion concern the completed groups, not how long a rung takes to compute.

**Proof.** If g_b=|GL_b(2)| then log₂ g_b=b²+c+O(2^(−b)) by the exact product for a general linear group. The complete rectangle F_b and square S_b in the cited proof have log orders 3b²+3b+1+2c and 3b²+1+2c, respectively, up to exponentially small error (the exceptional S₃ is irrelevant to the expansion). The completed pair W_b has log order 1+2log₂|F_b|. Write T−2=6q+j and b=q+3. The common earlier product has log order
    9∑_(k=3)^(q+2)(k²+k)+(4+6c)q+O(1)
    =3q³+27q²+(82+6c)q+O(1).
The initial J contributes a constant, and the GL errors are summable. The six remaining products have quadratic coefficients in q given by (3,6,6,9,9,12) and linear coefficients (21,39,42,60,63,87). These are obtained, in order, by adding the log orders of F_b, F_b S_b, W_b, W_b S_b, W_b F_b, W_b F_b S_(b+1). Substitute q=(T−2−j)/6 to obtain the displayed expansion. The quadratic terms in the consecutive difference cancel exactly for odd T. The three odd phases each give linear coefficient 1/2 on subtracting the preceding expansion from the next. For the even phases the quadratic terms reinforce, giving coefficient 1/12. As a separate check, every odd-to-even ratio of terminal orders is exactly 2|F_a|/|S_a| or |F_a|/|S_a| for the appropriate a=T/6+O(1); its log is 3a+O(1), again T/2+O(1).

The archive's [character transport through wreath mergers](https://github.com/eliottcassidy2000/math/blob/3df15ab8a1546d361728e79dcecf47503598f6d8/research/weil-complete-block-wreath-normalizers-and-character-clock.md) distinguishes a rank read from the structural move; [the alternating composition-factor count](https://github.com/eliottcassidy2000/math/blob/93c2a5c73244e9a48d530000248bde8899798024/research/littlewood-split-ternary-terminal-alternating-height-decoder.md) also singles out the terminal square but needs more than the order; the [Ferrers binary delay](https://github.com/eliottcassidy2000/math/blob/8c628918291c5f8b958056893fda3a3f4a4f5609/research/weil-e2-completion-delay-density.md) supplies a contrasting dyadic timing law rather than this pure parity asymptotic.
