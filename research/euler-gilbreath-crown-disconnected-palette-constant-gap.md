# All palettes with both shores disconnected: a constant-gap bound

The [four-palette theorem](https://github.com/eliottcassidy2000/math/blob/d2ff8f5c89d171f333697312fc2652709bd716d7/research/gilbreath-crown-both-disconnected-four-palette-all-width.md) suggests asking how far its live-singleton family can be from optimal at arbitrary palette size. The answer is a constant depending on the palette, not the width.

For m≥4 and 3≤q≤m put Q=q−2, L=K−2(q−1), and T(z)=binom(z+m−1,m−1). If L<0 no closed q-color rectangle has both shores disconnected. Otherwise define

    B=max_{w+v=L} T(w)(T(v)+Q).

The maximum M over both-disconnected q-color closed zero rectangles satisfies

    B ≤ M ≤ B+floor(Q²/4).

## Lower bound at every split

Use q colors numbered 0,...,q−1 and split v into v_i (i≥1). The left consists of pure color 0 and a translated simplex whose lower coordinates are a_i≥v_i+2 for i≥1, with no lower bound on color 0. The right consists of q−1 simplices with lower coordinates b_0≥1, b_i≥K−v_i−1. Their widths are w on the left and v_i on the right. The full color matrix has one constant row and one row of distinct nonzero colors.

Both shores are closed. Against the pure point, every right candidate needs positive color 0; against the left simplex the forbidden color is fixed by connectedness, hence is some i≥1 and needs b_i≥K−v_i−1. On the left, a nonpure candidate cannot violate color 0 throughout any right simplex, since its minimum color 0 is 1; it must meet every threshold a_i≥v_i+2. Distinct components cannot touch because their forbidden signatures differ.

The left pure point is invisible, and the main simplex has full coordinate read rank T(w), by vanishing of supported additive functions on two coordinate-zero faces. On the right, a supported additive function vanishes on the color-0-zero face, so depends only on color 0. Every color-0 slice has a point outside the right corners: the other q−1 colors can carry any remaining total up to K below the thresholds, as the sum of their caps is (q−1)(K−2)−v≥K. This inequality follows from v≤K−2(q−1) and q≥3. The function is therefore zero. The argument works in every characteristic, giving integral read independence by saturation. Concentrate all v in one right simplex to obtain rank T(v)+Q.

## Upper bound by concentrating widths and pricing extras

The [palette incidence theorem](https://github.com/eliottcassidy2000/math/blob/599e4f230181dfec444b8e9956e62afe7933d2c0/research/gilbreath-crown-global-full-palette-law-colored-incidence.md) gives N≥q+1 and total free width ≤K−q−N+3=L−δ, where δ=N−q−1≥0. There is a monochromatic component by monochromatic elimination. Its rank is at least one less than its size. Concentrating free widths on each shore bounds the two ranks by T(W_A)+e and T(W_B)+f, with nonnegative e,f and e+f≤N−3=Q+δ. Use at most δ additional width units to absorb extras until e+f≤Q; each extra absorbed costs at most one unit because T increases by at least one. Fill remaining width to L.

Exchange shores to assume X=T(w)≥Y=T(v). Then

    (X+e)(Y+f) ≤ X(Y+Q)+ef ≤ B+floor(Q²/4).

This comparison uses the named-color tree bound but keeps the two shores distinct. A useful sharper statement is that if the adjusted widths differ and X−Y≥Q, then the extra ef is canceled by e(X−Y) and the bound is B itself. The only other branches are equal widths and a finite set of small unequal widths (for fixed m,q). No claim is made about realization by consecutive primes.
