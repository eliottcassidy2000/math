# Five fair flags: exact repair at every integral refinement

This extends the [K5 obstruction](https://github.com/eliottcassidy2000/math/blob/0b51bcc636bd315a5b5b0b2000509f5ada90cee5/research/project-zeros-five-flag-gram-triple-gluing-sharp-obstruction.md), using the same [Lean pair-law read](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M81603.lean#L21-L23): upper-tail rectangles have mass given by intersection rank. For the five rank-8 flags in dimension 16, each pair prescribes disagreement 5/8 and each flag is fair. The extra test is whether one common chart of 16m equally weighted rows can approximate all ten laws at once. It is not a requirement of the Lean pair definition.

**Theorem.** The least worst-pair TV error is ceil(m/5)/(8m). If every row must occur as often as its sign reversal, the answer is unchanged except at m = 4 mod 5, where the numerator increases by one. At those rungs exactly four unpaired rows are necessary and sufficient to recover the unrestricted optimum.

Write D_ij for disagreement counts and d_ij=D_ij/2. Fairness implies D_ij is even and TV is |D_ij-10m|/(16m). Each row crosses at most six edges of K5, hence sum d_ij <= 48m. Consequently min d_ij <= floor(24m/5) = 5m-ceil(m/5).

## Exact witnesses and period five

Order the pairs as 01,02,03,04,12,13,14,23,24,34. For pair e, x_e is the number of rows whose minority shore is e; a_e of these have a plus minority and the rest have a minus minority. Here are certificates for the four residue rungs:

  m | x | a
  --|---|---
  1 | 0,0,0,0,4,2,2,2,2,4 | 0,0,0,0,2,1,1,1,1,2
  2 | 2,2,2,2,4,4,4,4,4,4 | 1,1,1,1,2,2,2,2,2,2
  3 | 2,4,4,6,4,4,6,6,6,6 | 1,2,2,3,2,2,3,3,3,3
  4 | 6,6,6,6,7,7,6,6,7,7 | 3,3,3,3,3,4,3,3,4,3

Check sum x=16m, sum a=8m, and deg(a)=deg(x-a) at each vertex. Then the chart is fair; d_ij=(deg(x)_i+deg(x)_j)/2-x_ij. The minima of d in these four charts are 4,9,14,19; the maxima are 6,10,16,20. Each maximum is at most 5m+ceil(m/5), as required for the absolute error. Adding four copies of each of the 20 oriented balanced patterns adds 80 rows and adds 24 to every d_ij. Thus these witnesses and the empty chart extend to all m (for positive multiples of five, use at least one 80-row block). The printed charts were replayed through m=60; period-five concatenation is the proof for all m.

## The complement obstruction and the minimal repair

In a complement-paired chart, choose one representative of each pair of rows. Modulo two, d_ij is the XOR of the representative column parities at i and j. Thus the odd d_ij form **one cut** and number at most six, no matter how many rows are unbalanced.

At m=5q+4 the claimed unrestricted lower threshold is 24q+19, odd; at most two edges can exceed it because 48m-10(24q+19)=2. At least eight edges would then be odd, impossible for one cut. The next-lower threshold is optimal in the symmetric chart: concatenate the rung-1 and rung-3 symmetric witnesses plus q symmetric blocks of 80. The rung-4 unrestricted witness has exactly four rows left after maximal complement cancellation, and adding symmetric blocks does not change that number. Fewer than four cannot help: the residual count is even and residual columns are fair; two residual rows would be complements and would already have canceled.

The four residual rows in the certificate come from the alternating square 1–2–4–3–1: x is odd precisely on that square, and a−(x−a) alternates −,+,−,+ along it. This is a signed cycle repair, not an independent sign choice at an edge. The same marked pattern persists across every fifth refinement. Neither the synthetic joint-law optimum nor its complement tax establishes a Frobenius transport or a global arithmetic height inequality.