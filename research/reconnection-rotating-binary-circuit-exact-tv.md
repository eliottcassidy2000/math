# A rotating bank whose first partner signal occurs at any chosen order

This complements [the fixed-bin budget](https://github.com/eliottcassidy2000/math/blob/982ae1b5889ef2093ab8d4546ae90ef083f68809/research/reconnection-pooling-exact-information-budget.md) and [the rotating pair-projection law](https://github.com/eliottcassidy2000/math/blob/8ece98298f0d85028c2db2236fb9668a82c6e5f4/research/reconnection-rotating-pools-projector-overlap.md). All two-draw partner information can vanish *exactly*, yet the whole word still separates calibrated null from reinforcement.

Take a symmetric unit-reinforcement Polya urn of total initial mass A>0 on labels v in F2^d. Under the calibrated null successive labels are independent uniform; under the urn law they are exchangeable reinforced draws. At time j keep just the bit a_j dot v_j for a nonzero binary mask a_j, and discard the rest of the label. Set Y_j=(-1)^(a_j dot v_j).

For any set S of times the exact Walsh moment is
`E product_(j in S) Y_j = [sum over partitions pi of S with XOR_(j in B) a_j =0 for every block B of pi, of A^|pi| product_(B in pi)(|B|-1)!] / rising(A,|S|)`.
Here the empty moment is 1. To see this, realize the urn by seating each draw at a new table at rate A or at an existing table at its size; each table gets an independent uniform label, not necessarily distinct from the labels of other tables. A prescribed partition then has numerator A^|pi| times the factorials obtained from successive attachments to each table; average the character product separately at each table. Walsh inversion recovers the complete output distribution. This uses named linear readouts, not just their bin counts.

## Pure circuit with no proper marginal signal

Use r-1 linearly independent masks and their XOR as the r-th mask. Every proper subset is linearly independent, so its observed bits are exactly iid fair, under *both* models. At order r, only a single table holding all r draws can give a nonzero character product. Put
`rho=(r-1)!/[(A+1)(A+2)...(A+r-1)]`.
Then the reinforced word probability at a binary word x is
`2^(-r)[1+rho*(-1)^(sum x)]`,
and the exact TV gap from the independent null is rho/2. Even-vs-odd parity achieves the entire TV. For r=3, the exact gap is 1/[(A+1)(A+2)]; all three two-draw laws agree perfectly with the null, rather than just their leading scores. Direct integer-urn enumeration checks r=2 through 5 at initial mass two per label.

For r=3 there is a literal tournament observer: on the [two-arc four-class chart](https://github.com/eliottcassidy2000/math/blob/b95b1226692784a527edba264083c1ae245a5f10/research/petersen-partner-two-arc-plus100-reader.md) use mark 02 on the first draw, mark 13 on the second, and the named endpoint XOR on the third. The draw at each time is a latent choice of the two switch bits, not a requirement that the three tournaments be identical. This is a finite exact information result, not a rotating-bank many-draw Gaussian limit.

For higher order, choose the support of any binary stencil with independent tap masks followed by their XOR. The dimension of the hidden readout is governed by the shortest linear dependency rather than by the number of bins; repeated-character pairs are only the order-two special case. The displayed partition rule additionally records disjoint circuits and interactions of overlapping ones.
