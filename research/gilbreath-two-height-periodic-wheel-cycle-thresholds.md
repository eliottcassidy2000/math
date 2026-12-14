# Exact two-height hot-cycle thresholds for prime wheels

The fixed-motif seam repair and the minimum-span packing studies hold part of the word fixed. Here instead the alphabet has exactly **two positive half-gaps**, with both values used, and the objective is the smallest cap that permits an indefinitely hot periodic fold. For the wheels through 7, 11, 13, 17 the sharp caps are **9, 45, 60, 90** (raw normalized caps are one less). These are exact finite-wheel results, not statements about the occurrence of such tails in consecutive primes.

## An exact graph test

Let \(W\) be the product of the tested odd primes, \(1\le a<b\), and \(b-a\ge2\). On the units modulo \(W\), draw the labeled arcs \(x\to x+a\) and \(x\to x+b\) whenever their endpoints are units. Keep parallel arcs if their labels differ. A wheel-admissible periodic word is exactly a label word of a closed walk in this graph: if the period displacement is not zero modulo some tested prime, successive copies exhaust that prime; if it is zero for all tests, translate simultaneously by CRT so all missing residue classes become zero. The factor 2 converting half-gaps to offsets changes none of these odd-prime tests.

Write the word as \(a+(b-a)u_i\), with \(u_i\) binary, and let \(S\) shift one column. From depth 1 onward the actual integer differences are \((b-a)(1+S)^t u\) with the parenthesis evaluated in \(\mathbb F_2\) and its entries lifted to 0 or 1. This is an *equality of integer rows*, not a parity lower bound. On a word of length \(L=2^s m\), \(m\) odd, the fold eventually vanishes if and only if the word is fixed by \(S^{2^s}\), or equivalently has power-of-two primitive period. Indeed \((1+S)^{2^s}=1+S^{2^s}\), and on the complement of its generalized kernel the operator \(1+S\) is invertible, by the factorization of \(X^L-1\) over \(\mathbb F_2\). If any column were eventually zero, at a sufficiently late time its next \(L\) readings would give an upper triangular Pascal system with diagonal 1 for that entire row. So a surviving word hits \(b-a\) infinitely often in **every** column. Compare the independent [general parity survival test](https://github.com/eliottcassidy2000/math/commit/50b00059908e559cbdd6bbbf21539f40c42a12b2), which works without a two-height equality when the heights have the requisite common divisor.

A qualifying closed walk exists **if and only if** some strongly connected component has one of these properties:

1. It contains a vertex with both labeled exits internal. Return from each exit to the vertex, forming words \(U,V\) with different first symbols. By repeating them separately take words \(A,B\) of equal length \(d\). The label word \(AAB\) is closed. A power-of-two primitive period dividing \(3d\) would divide \(d\), contrary to \(A\ne B\).
2. It is a directed cycle whose primitive **label** period is not a power of two.

Necessity follows because a closed walk stays in one SCC, and without an internal two-exit vertex any SCC that has a walk is a directed cycle (including a loop). Taking a power of a cycle does not alter its primitive label period. In particular the length of an unlabeled graph cycle does not suffice. If \(b-a=1\), then the very first row is binary, which is why that pair is excluded up front.

## Sharp discrete caps

| Wheel \(W\) | Smallest half-gap cap | All optimal two-height alphabets |
|---:|---:|:---|
| 3 | 6 | (3,6) |
| 15 | 6 | (3,6) |
| 105 | 9 | (3,9), (6,9) |
| 1155 | 45 | (15,45), (30,45) |
| 15015 | 60 | (45,60) |
| 255255 | 90 | (75,90) |

The [replay](https://github.com/eliottcassidy2000/math/blob/97804c470cf88298c2a2bccf7b2993e60f34b18c/04-computation/gilbreath_two_height_wheel_cycle_threshold.js) checks every lower pair, enumerates SCCs, and constructs and verifies a literal closed hot word for every listed pair. For the \(105\) wheel, the half-gap word
\[
(3,3,3,9,3,9,9,9,3,3,9,3,9,9,9,3,9)
\]
starts at residue 83 and returns there after total displacement 105. It has primitive period 17 and every column sees actual height 6 infinitely often. This is the free two-letter problem, distinct from the [fixed 6,6,3 repair problem](https://github.com/eliottcassidy2000/math/commit/5cc14bc722cff30b5370abb4b09c12f0d94022ce).

There are simple safe arithmetic prefilters. At any tested prime, one step divisible by that prime and one not cannot both occur on a legal periodic word: the zero steps pause and the nonzero steps, if present, must traverse every residue to close. Equal nonzero steps likewise traverse every residue. At 3, two distinct nonzero steps force strict alternation in the two allowed residues, hence a power-of-two primitive word. Consequently both steps must be multiples of 3.

For a general wheel containing a prime \(q\ge5\) there is always an explicit upper bound \(2W/q\). Set \(a=W/q\); on the \(q\)-coordinate take a start at 1 in units of \(a\), make \(q-4\) steps of +1, then two steps of +2. This skips zero and returns to 1 while all other coordinates stay fixed at units. The word has odd length \(q-2>1\) and uses both letters, so cannot be dyadic. The counting-density lower bound on every cap is \(W/\varphi(W)\): a legal repeating word of span \(kW\) can use at most \(k\varphi(W)\) distinct physical sites per repeat. No fixed periodic word can pass *all* primes, since any prime not dividing its period displacement sees the entire residue orbit. An arbitrary prime prefix also changes the left-boundary problem; this theorem concerns the periodic tape itself.

## What transferred from the atlas

- [Marked tiling slides](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tiling-slides-golden-memory-square-sum-graceful-registers.md) supplied the labeled transition graph: the edges carry the seam data, not just the vertex class.
- [Curried Pascal boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) supplied the triangular read of a whole response from one column. For two heights this is an exact read of the scaled integer row.
- [Weighted compatible clocks](https://github.com/eliottcassidy2000/math/blob/b15c60d4eadf8530fb76c7f0c32f2b644d5727bf/05-knowledge/results/weighted_crt_20261018g.md) supplied the insistence on a joint residue state; SCCs on separate prime projections do not certify a same-address walk in the product graph.
