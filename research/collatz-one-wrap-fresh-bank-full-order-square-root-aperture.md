# One wrap and square-root aperture suffice for full order identification on a fresh merger bank

**Proved on both signed rails.** For any G, one can choose G actual distance-12 merger pairs in an arbitrarily narrow relative order band such that a common square of radius asymptotic to the square root of the minimum order identifies the exact hidden order (scale and break class) with one bad product report, using only first-wrap products. The optimal fixed bank has **3(2G−1)** distinct cells. An adaptive bank uses at most **3⌈log₂(2G)⌉**. The same fixed optimum holds if the aim is only the break class. This chooses fresh orders; it does not improve the wrap threshold of the preassigned 30-wrap Petersen layout in [Weil's full-order result](https://github.com/eliottcassidy2000/math/blob/a044b53e72e0c17be7dab987db70a8ef25645f4a/research/weil-collatz-three-wrap-full-order-identification.md).

## First-wrap witnesses

Take x_i=x_0+1536 i for i=0,...,G−1, with x_0≡17 mod 1536 on plus and x_0≡315 mod 1536 on minus. Set m_i=x_i(x_i+1)−9. The residues are 297 and 1227 respectively, so at large x_0 every pair (m_i,m_i+12) is an [actual equal-time merger pair](https://github.com/eliottcassidy2000/math/blob/c626a369e121c56af686a3da011e423a52a1c80d/research/collatz-actual-mergers-sharp-square-crop-parity-gap.md). The three products in its half-open separating interval are
```
(x_i−a)(x_i+1+a) = x_i(x_i+1)−a(a+1),   a=0,1,2.
```
Their losses from the first product are 0,2,6, all within the nine-unit slack. To separate m_i+12 from m_(i+1), use the three diagonal cells (x_i+b,x_i+b) for b=3,4,5; their products lie in the corresponding gap for all sufficiently large x_0. Products are distinct, even across adjacent intervals. Every coordinate is at most R=x_(G−1)+3 (for the between-pair products the previous x_i+5 is smaller), and all are valid in all tables. We have R²<2m_0 and R/sqrt(m_0)→1 for fixed G and x_0→∞. The order band shrinks relatively in the same limit. No zero-wrap crop can distinguish any orders.

After removing the known parity of the product, a cell of product P reports the threshold [m≤P] for hidden order m. Thus there are three physically distinct copies available for each adjacent rank threshold; this is not rereading one physical cell.

## Costs and the class-only distinction

For a fixed bank, every adjacent pair of the 2G sorted orders needs Hamming distance at least three. This is necessary even for break-class-only, because the smaller member of a pair is always the same break class on the chosen rail, so the classes alternate throughout the sorted list. A first-wrap threshold can distinguish only one adjacent pair; hence 3(2G−1) is necessary. The displayed cells suffice for all adjacent and farther pairs, establishing both fixed optima. For adaptive reading, ordinary binary search with one majority triple per visited threshold uses at most 3⌈log₂(2G)⌉ queries.

On any truthful adaptive transcript, the zero-lie candidate set is an interval of ranks. With allowance for one wrong report, the feasible set is still an interval on that transcript: relaxing the greatest lower bound or least upper bound can extend the zero-lie interval on either side, and every such relaxed interval intersects the zero-lie interval. Therefore even a class-only procedure on truthful branches must narrow to a single rank. In particular it needs at least ⌈log₂(2G)⌉ queries in the worst case. This argument makes no claim about the exact adaptive additive redundancy or about inconsistent transcripts.

The construction complements the [all-scale five-vote bank](https://github.com/eliottcassidy2000/math/blob/a26fde7f661110a1498582a0378d8893b482972f/research/collatz-all-scale-three-five-literal-votes-linear-wrap.md): cheap aperture forces a rank threshold per parity read; many-wrap cells can bypass scale identification to decide the class directly. Neither observation supplies a Collatz descent theorem.
