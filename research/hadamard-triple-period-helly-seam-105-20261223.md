# Triple-period Helly seam: exact 105-clock threshold (pass 122)

Directory 000061: operational technology excluded. Independent extension of [cross-period seam](https://github.com/eliottcassidy2000/math/commit/ed8c12d7a1c3e6a030e212aac94ce4024c333ec3). Write C_d for q-letter binary words invariant under subgroup of order d|q; N_t is the Hamming neighborhood of radius t.

## General bounds
For distinct odd primes p_1<...<p_k dividing q and k>=2, the first t at which

    intersection_i N_t(C_{p_i}) strictly contains N_t(C_{product p_i})

lies between (p_k+p_(k-1)-2)/2 and sum_i(p_i−1)/2, inclusive. Lower bound: merge the largest two codes first; below their cross-seam threshold every joint close observation is close to their intersection. Then merge the product code with the next smaller prime: its cross threshold is even larger (the proof of pass121 holds for coprime odd orders). Continue to all primes. Upper bound: in one product-grid block mark one common root and (p_i−1)/2 other points on each named coordinate line through it. Weight w=1+sum_i(p_i−1)/2. Each full coordinate line is invariant in its own direction and distance w−1 from the observation. Nearest full-block constant is zero, at distance w; other blocks are zero. Thus a genuinely joint witness is obtained with precisely the displayed upper budget.

## Exact ternary stack at 3,5,7

For every multiple q of 105, the first budget is 6, not the pairwise lower bound 5. The 7-clock center forces the missing admission price. Suppose a binary word W is within 5 of C3,C5,C7 but not C105. Choose nearest B in C7. Since d(B,C3), d(B,C5)<=10, and B is constant on each order-7 orbit, each quotient distance to those codes is at most floor(10/7)=1: majority along any 3- or 5-direction aligns entire 7-orbits. By the two-direction threshold in the length q/7 quotient (3+5−2)/2=3, B is within one quotient edit of the intersection. If zero, it belongs to C105, contradiction. Otherwise complement the common baseline on each full 105-block (an isometry preserving all codes). B becomes a single black 7-line.

Write d for number of deletions from B and a for additions off it, d+a<=5. W weight w=7−d+a. Because zero is in C105, w>5. The necessary saving over the zero center under each of the 3 and 5 direction majority repairs is delta=w−5>=2a−3 and at least one. A line of length l containing k black sites saves max(0,2k−l). A 5-line has at most one original black site, and therefore any positive contribution takes at least two additions.

- a<=1: no positive 5-line.
- a=2: delta>=1; a single 5-line must contain both additions plus a surviving original site.
- a=3: delta>=3; at most one positive line; it needs all three additions plus an original site.
- a=4: delta>=5; two positive lines would split 2+2 and save at most two. One line must take all four additions plus an original site.
- a=5: delta>=7, impossible. One 5-line saves at most5; two positive lines save at most 2a−6=4, and three need >=6 additions.

In all remaining cases every addition is in the same 5-line meeting the black 7-line. A 3-line meets their union in at most one point (both have the same fixed 3-coordinate), so no positive 3-line exists. Contradiction. This argument holds even if some additions/deletions are elsewhere in the length-q tape; any such move cannot evade the count.

The general star witness at t=6 uses seven black points: one common root and respectively one, two, three other points on the 3-,5-,7-lines. Each complete line lies at distance6; full block constant at distance7. Hence exact threshold6 at every multiple of105.

## Atlas roots and peer bridge
- [Bott pairwise free glue](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bott-free-pairwise-helly-and-first-nonfree-hole.md): pair agreement versus a true joint lift.
- [Annealed connected majority patches](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/annealed-biased-majority-connected-patch-census.md): count additions on physical lines, not duplicated support.
- [Two-axis multiplier frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/axis-clearance-two-axis-multiplier-frontier.md): explicit off-axis debt.
Shannon's flagged-erasure phase-block law similarly keeps physical lines, but this is deterministic Hamming distance. The 3,5,7 stack has an exact additional third-axis cost, relevant to our modular-gluing analogy; no deduction about actual arithmetic shtukas is made.
