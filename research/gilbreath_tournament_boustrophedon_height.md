# A sharp height cap for tournament comparison triangles

The comparison-chart construction in [earlier work](https://github.com/eliottcassidy2000/math/commit/016cac072c182f0bdf3e8907b5650488a0b9dc78) assigns the comparison producing the entry on the interval [i,j] to the edge {i,j}. Given the edge signs in advance, how large must the original integers be in the worst case? This is an offline problem, not the reserve required to freeze successive prefixes in the [online construction](https://github.com/eliottcassidy2000/math/commit/65f31d3e1c2ed448daaec478da3466f4a59b3f38).

**Theorem.** Let n≥1, M≥1. Prescribe every strict comparison sign and allow arbitrary prescribed residues mod M for the n raw integers. The least universal cap on the largest raw integer, with all triangle entries positive, is exactly M b_(n−1), where

    sum_(k≥0) b_k z^k/k! = exp(z)(sec z + tan z).

For M=1 the first caps are 1, 2, 4, 9, 24, 77, 294, 1309, 6664. There is no requirement that non-neighboring entries be distinct.

### Upper bound: an order-statistic lemma for signed walks

For a walk on m+1 vertices with strictly positive step lengths d_1,…,d_m and arbitrary signs, let x_(0)≤…≤x_(m) be its sorted heights (ties repeated). Then x_(k)−x_(0) is at most the sum of the k largest step lengths. In fact pick a minimizing vertex and any interval of k edges containing it. Each of its k+1 vertices is at most the sum of those k edge lengths above the minimum, by the triangle inequality. This proves the bound for every k simultaneously.

For the modular problem, start with the prescribed raw residues. Propagate them toward the apex by signed subtraction using the given signs, so each desired upper row residue difference agrees with its signed lower row residue. Now lift **from the apex upward**. Start with its least positive representative (≤M). Given a positive lower row, read its entries as the step lengths of a walk and use the assigned signs. All residue requirements hold after a common integer translation, since all signed increments already have the correct residues. Translate to put the minimum in {1,…,M}; exactly one such translate works. Positive lengths mean every prescribed comparison holds strictly.

Define A_0=(1). To build A_(r+1), start at 1 and append successive partial sums of the entries of A_r in reverse order, each with initial term 1. Thus the next rows are (1,2), (1,3,4), (1,5,8,9). The order-statistic lemma now proves inductively that the sorted lifted row of length r+1 is bounded coordinatewise by M A_r. This argument retains the whole sorted row, not just its total or largest entry.

### Lower bound: alternating directions attain the full cap

Require all raw residues to be zero mod M. Then every row entry is a positive multiple of M. Choose the signs constant along each comparison row and alternating between rows. Each row of any realization must be monotone, with direction opposite that of the row below (the apex has one entry so its direction does not matter). From the minimum end of an upper row, its step lengths are the lower row in descending order. By induction the sorted entries of any realization are then coordinatewise **at least** M A_r: start at a minimum ≥M and add, in order, the entries of the lower row's sorted list in reverse. This proves sharpness. If only the raw span is measured, the same argument instead gives the sharp cap M(b_(n−1)−1), including on the all-zero residue instance.

The right ends of A_r are the [Millar–Sloane–Young boustrophedon transform](https://arxiv.org/abs/math/0205218) of the all-ones sequence, by their recurrence with seed 1 on every row and Theorem 1. Their path decomposition splits each path according to which row seed it starts from, contributing binomial(n,k) times the (n−k)-th secant–tangent number for seed k. Thus the angular functions arise from an extremal alternating sign chart, not a numerical fit. The transform is classical; the theorem here identifies its precise role as a height obstruction.

### Why the finite chart theorem does not pass to the reals at infinity

There is a *fixed* infinite comparison chart, not an adaptive adversary, whose every finite restriction lifts to the positive integers but which cannot lift even to nonnegative reals. Choose signs so that comparison rows require the first difference row strictly decreasing and the second difference row strictly increasing (finish the other signs arbitrarily). Successive entries of the first difference row then drop by the second-row entries, at least its positive first entry. The first difference row must eventually go negative. In particular, allowing arbitrarily fine real spacing cannot make every infinite comparison chart realizable. This differs from the online integer obstruction, which chooses new signs as it responds to a given realization.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/6f498a8a592d76669ef93c01d805fb57b465617b/research/gilbreath_tournament_boustrophedon_height_replay.js) checked all sign patterns through width six with three residue tests each (101,601 cases), and checked attainment in the unmarked and all-zero-mod-three cases. This is an unconditional result about comparison charts of positive integers, not about prime gaps or Gilbreath's conjecture.
