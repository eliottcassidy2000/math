# Exact one- and two-channel criterion for arbitrary Witt marks

In the [pair-visible window](https://github.com/eliottcassidy2000/math/blob/cc72bea5877911ccf2995f05a79c7398333a6b1d/research/rh-witt-pair-band-nonunit-marks-and-crt-sharp-footprint.md), a width-w chart is a factorization K=UV through w channels with K_ii=c_i and K_ij K_ji=0 for every distinct pair. Let G have one vertex for each nonzero mark and edge ij exactly when c_i c_j≠0. The distinction matters: pair independence asks that the corresponding minor equal the actual product c_i c_j, which may be zero for individually nonzero marks.

Over Z/p^k the width is:
- zero if all marks vanish;
- one if there is at least one nonzero mark but G has no edges;
- exactly two if G has an edge but no four-clique;
- at least three if G has a four-clique, with equality if its clique number is at most six.

Thus absence of four mutually interacting marks is not just necessary but sufficient for two channels, no matter how many individually visible marks there are. Over Z/m, test every prime-power component independently and take the maximum width, by [gluing the factors coordinatewise](https://github.com/eliottcassidy2000/math/blob/1ed4948af4efc7b6bf7cb6fdb093b674efc5f637/research/rh-witt-exact-crt-channel-gluing-and-small-widths.md). In particular a four-clique assembled across different primes need not force a third channel.

## Proof by grouping coefficients, not dropping named taps

In one prime-power component write v_i=v_p(c_i). The heavy marks, those with 2v_i<k, form a clique; the other marks are independent. Give each heavy mark a separate color. Each light mark with a nonneighbor among the heavies can use that neighbor's color; the other lights all use at most one extra color. The number of colors equals the clique number: if that extra color is used, any such light extends the heavy clique. In the all-light nonempty case this gives one color. In particular, if there are h heavy marks with h>0, the extra color is forced exactly when some light valuation v satisfies v+max_(heavy i) v_i<k.

For any classification into q colors, take a q-label pair chart P with P_aa=1 and P_ab P_ba=0 for a≠b. Set K_ij=P_(color(i),color(j)) c_j. This retains a separate row, column and switch for each tap. It is still a factorization of the same width because it copies the rows and columns of a factorization of P, then scales columns. Between different colors reciprocal products vanish by P; within one color they vanish because c_i c_j=0. For q≤3 use the width-two three-label block

    [ 1  1  0 ]
    [ 0  1  1 ]
    [-1  0  1 ],

or a principal subblock. For q≤6 use the [width-three Pascal block](https://github.com/eliottcassidy2000/math/blob/9b5bfc58b6e823bcb3542d27bdd5742c68051676/research/rh-witt-sharp-layered-carrier-for-pair-visible-band.md) with the same duplication argument.

Conversely width one gives K_ij K_ji=K_ii K_jj, excluding any edge. A four-clique excludes width two by the [local normalization and pole obstruction](https://github.com/eliottcassidy2000/math/blob/a633a70af906890e460a491f58c8703cbd1c2ed0/research/rh-witt-four-nonunit-taps-two-channel-impossibility-all-primes.md); apply it just to those four names.

For a small contrast mod 16, both (2,2,2,8) and (2,2,2,4) have three heavy marks. The former needs two channels since 2·8 vanishes, so 8 can share with any of the three heavies. The latter needs three channels because all six pair products survive. Thus the heavy count controlling asymptotic scaling does not settle the small exact width.

This uses the same distinction as the [marked Sudoku column chart](https://github.com/eliottcassidy2000/math/blob/2472a6841300fabf04e84298f538b0932eff8254/research/sudoku-size-five-tilings-eight-by-eight-rank-boundary.md): grouping carrier coordinates can preserve every named switch without asserting that the named inputs themselves are identical. The classification is for pair windows and central channel width, not for windows with triple interactions or for RH.
