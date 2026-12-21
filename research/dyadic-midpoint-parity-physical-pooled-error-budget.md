# Dyadic midpoint leaf-parity readout: pooled versus physical bit cost

This extends [Euler's integral midpoint tree](https://github.com/eliottcassidy2000/math/blob/bd18ab20118aa9c4b7280cf0fd5a21ff85d86a55/research/euler-halves-odds-evens-dyadic-pythagorean-gluing.md), the [half-natural joint register and wedge](https://github.com/eliottcassidy2000/math/blob/5ab74df9e3967fcf3c33f1f845f38703010d44f9/research/half-natural-pythagorean-wedge-dyadic-exchange-gluing.md), and the archive's half-grid/Ferrers comparison idea. It identifies an exact communication-price gap that survives despite the orthogonal energy identity.

Let N=2^h, h>=1, have integer leaves. The raw midpoint record is the root sum S and one signed child difference D_v at every internal node v of height j. Assign scale j=h to S and j=height(v) to D_v. The inverse of the raw record adds S/2^h and each signed D_v/2^j along the path to the leaf.

## 1. Identical coarse data, a smaller exact parity ambiguity

Suppose every raw register of scale j has been read modulo 2^j. All records are promised to lift to integer leaves. For two records with identical coarse data, write each difference as 2^j times an integer for that register. Its contribution to the leaf difference is ±that integer on the subtree support. Modulo two the signs disappear; the root sum gives all ones, and the D_v contribution is the indicator of its subtree. Thus leaf parity ambiguity is precisely the space of vectors constant on each bottom sibling pair: all the indicators are unions of those pairs, and the bottom pair indicators themselves occur independently. The ambiguity dimension is N/2.

A more general uniform loss of t bits of scale, 0<=t<h, means each raw register is known modulo 2^max(j−t,0). Then two compatible records differ in a leaf parity pattern having even sum on every height-(t+1) subtree. To see necessity, descend from the root; divisibility of the sum and difference by 2^(j−t) implies divisibility of the two child sums by 2^(j−t−1). To see sufficiency, take any such parity pattern and adjust each height-(t+1) subtree's leaf values by even integers to make its sum zero. Then all large-height raw sums and differences vanish, while the lowest t levels have no restrictions and the height-(t+1) differences are even. Hence the ambiguity dimension is exactly N−N/2^(t+1). For t=h there is no coarse information and dimension N.

These are counts of different leaf parity targets, not independent ambiguities of the raw integral lattice.

## 2. The same target requires N physical reads but only N/2 pooled reads

Return to t=0. The next bit at each raw register is the parity of the integer quotient by its scale 2^j. Reading all N such bits suffices to recover every leaf parity by the inverse formula, using carries already fixed from the coarse data.

Conversely no one of these bits can be skipped, even with adaptive physical reads of higher raw bits. On the all-zero record compare the alternative raw record which is exactly 2^j in that one coordinate and zero in every other coordinate. It lifts to integer leaves (±1 on the corresponding subtree), and changes the target parity. The two raw records differ in just the one physical binary bit, so any correct all-zero branch must read it. This proof uses actual marked lifts; positive leaves, if desired, can be arranged by adding a common sufficiently large integer to all leaves and choosing a zero next-bit baseline (or a sufficiently high power of two). Thus N physical reads are exactly necessary and sufficient in the worst case.

With unrestricted pooled Boolean reads, only N/2 more bits are necessary and sufficient: the target space has 2^(N/2) elements, and one leaf parity per bottom sibling pair determines all the rest from the known within-pair XOR. A pooled query is a Boolean function of the integral inverse of the marked raw record, not an assertion that it is a single physical raw bit. This is a sharp factor-two separation despite identical orthogonal energy bookkeeping.

## 3. One wrong physical reply: optimal mixed parity overhead

Read the N raw next bits exactly once and allow extra fixed Boolean queries of their true values. There may be one wrong bit anywhere among the N raw and the extra replies. At a fixed coarse record the N next bits vary independently: arbitrary multiples 2^j in the raw coordinates are always integrally liftable, so we have the full N-bit cube as the allowed input model.

The remaining target difference is A z over F_2, where each column of A is the subtree indicator expressed in bottom-pair coordinates. There are N−1 distinct nonzero columns: S and the root difference have the same indicator, while all other node supports are different.

Suppose there are r extra fixed Boolean checks, possibly nonlinear. On inputs 0 and e_i the raw transcript distance is one and the target differs, so their check words differ from the baseline in at least two positions. For e_i and e_j with distinct target columns the raw transcript distance is two, hence their check words must differ. Thus the number 2^r−r−1 of length-r words at distance at least two from the baseline must be >=N−1, i.e.

    2^r−r >= N.

Because N=2^h, the minimum is r=h+1 (for h>=1). It is attained by a linear parity bank: assign distinct length-(h+1) binary labels of weight at least two to the distinct subtree columns, reusing the same label for the S and root difference pair, and read the corresponding parity checks. A raw difference of weight one has at least two further differences, one of weight two and different leaf parity has at least one further difference, and any raw difference of weight >=3 already separates the corrupted balls. Thus all target-distinct transcript pairs have distance >=3, proving one-error correction without recovering irrelevant raw ambiguity.

For h=3 this gives 8 raw reads plus 4 mixed parity checks; a full 8-bit source does not have to be distinguished from the single invisible root-pair error pattern. For general h the extra h+1 is logarithmic despite N physical registers. Unrestricted pooled one-error cost for the N/2 independent target bits is exactly N/2+h for h>=3 (Hamming sphere lower bound; shortened binary Hamming code of redundancy h), and 3,5 for h=1,2 respectively. These are separate access models.

## Transfer

The core distinction is the same as the old two-lattice missed-direction work: retaining the right parity class determines the target, but physical register errors need the actual mixed comparison. The rooted binary Haar energy equality is not a proof of any adaptive arithmetic height bound. It does, however, give a concrete exact instance of arithmetic information geometry where the number of surviving *physical* read positions is twice the target information and the optimal repair is a small marked-subtree code, not a larger energy estimate.
