# Exact two-sheet interlacing recursion for all dyadic optima

The [dyadic palette word dictionary](https://github.com/eliottcassidy2000/math/blob/df96f8a23fa05f57ebeb6a55c2d77ff0141987b8/05-knowledge/results/cauchy_erdos151_dyadic_circulant_minimum_palettes_cube_20261212.md) turns the optimum into a binary word. The following recursion is on the *entire* optimum family, not just the three aligned slices. It also gives a simple parity lift of any word and recovers the [negative-binary height maximizers](./euler_erdos151_negabinary_height_exact_dyadic_extremizers_20261212.md) recursively.

Let W_r be the optimum word set on 3·2^r sites and F_r=|W_r|. For r>=1 write
`z_i=1-w_i-w_(i+1),   U_i=z_(2i),   V_i=z_(2i+1).`
Then there is a bijection between W_r and ordered pairs U,V in W_(r-1) satisfying this marked interlacing rule:

> If a,a' are consecutive cyclic one-positions of U, including the last-to-first gap, then V has exactly one one in [a,a').

Indeed higher doubling constraints on z split into its two parity lanes. In each lane the largest-step pure triangles enforce its weight 2^(r−1), and the preceding levels give exactly W_(r−1). Conversely, a binary cyclic z with both lanes of that weight has a preimage w iff consecutive ones in z have odd cyclic gaps. To see this, a z-one pins w_i=w_(i+1)=0. At a z-zero the adjacent w bits must be complementary, and a run of such zeros connects two pins iff its length is even. The extension is unique. Consecutive z-ones have odd gaps exactly when they alternate between even and odd lanes, which is the displayed marked interlacing condition. Summing z=1−w−shift(w) gives the required weight of w, and the higher dyadic constraints are inherited from U,V.

Thus F_r is the number of nonzero entries in the square binary comparison matrix indexed by W_(r−1) on both axes. It counts oriented interlacing, not a product of the two marginals. In particular `F_r<=F_(r−1)^2`, so the **full entropy per triplet has a limit** and decreases to it:
`1 <= lim_(r→∞) log2(F_r)/2^r <= log2(575265)/16 < 1.196.`
The lower bound is from the known cube; the finite upper number uses Cauchy's exact order-48 census. This does not determine that limit or assert it equals the aligned-slice limit.

## Diagonal lifts, exact height and count

For a diagonal pair U=V the recovered word has w_(2i)=0, w_(2i+1)=1−U_i. Conversely any optimum supported on odd sites has this diagonal reading. The even-site version is its translate; they are disjoint and have equal size, so exactly 2F_(r−1) words of W_r have all ones on one parity.

For the odd-site lift,
`D_w(2i)=−D_U(i),   D_w(2i+1)=−D_U(i)−1,`
after normalizing the prefix heights at 0. Hence its all-site height range and its gap-height range each increase by one. Starting from the three r=0 words, successive parity lifts therefore produce *all* the largest-height words: each of the two first-step phases is distinct by parity, and the exact range theorem counts exactly 3·2^r of them. In particular the rare maximum-height part is obtained by the simplest relation in the whole comparison matrix, the diagonal and its shifted copy, rather than by a high-entropy bank.

One real relation survives forgetting a parity lane: the two rows have to interlace in the consecutive intervals of the first, not merely have equal cardinality. This is an exact square-matrix dictionary; it does not identify the rows with tournament isomorphism classes or settle unrestricted #151.
