# Sharp digit thresholds for projective repair: 24, 25, 48, and the 144→1440 test

The [exact Farey repair rule](./first-25-farey-projective-defect-tree-optimal-repair.md) minimizes the sum of occupancies along a nested projective direction. The first level has p+1 directions and every subsequent node has p children. Marks in this note are the primitive parts of columns; initial contents factor out. The determinant scale is shared by the same saturated board.

## How many rays can make one more digit matter?

For N unit-weight marks, depth d can change the optimum only if N≥(p+1)p^(d−1). At that exact threshold the optimum changes **if and only if** every depth-d direction has exactly one mark. Filling all directions attains the threshold; at any larger N add the surplus in one leaf and retain a different root branch, so there are examples where the digit still matters.

Proof with a generic first arity q and p-ary splitting thereafter. At depth one all q buckets need a mark. For d≥2, suppose the minimum changes. Every branch attaining the old minimum must itself strictly increase at internal depth d−1. Inductively each has at least p^(d−1) marks and its old score including its root is at least L=p+p²+⋯+p^(d−1). But a branch of smaller occupancy has an old greedy path of score at most Σ_(j=0)^(d−2) floor((p^(d−1)−1)/p^j)<L, a contradiction. Thus every branch has at least p^(d−1) marks, and the same argument supplies the inductive lower bound on the old minimum. At equality of the total each branch has exactly p^(d−1) marks, so greedy bounds every old score by L. Every branch must therefore strictly increase; repeat inside to get one mark per leaf. Conversely the uniform occupancy board changes L into L+1.

The exact worst-case score over all N-mark boards is

    max F_p(d) = Σ_(j=0)^(d−1) floor(N/((p+1)p^j)).

Greedy gives the upper bound. For equality, write each index i from 0 to N−1 with least digit base p+1, then subsequent digits base p; assign its successive digits as the direction path. Each prefix level has its floor or ceiling occupancy. Distinct primitive rational rays realizing these assignments simultaneously at any finite list of primes exist by CRT. Assign indices 0 and 1 the two coordinate axes, using those labels at each prime. For every other index choose a nonzero first coordinate in its prescribed residue classes; in selecting the second one, additionally avoid primes dividing the first coordinate outside the CRT modulus. Varying the second coordinate then avoids previously selected rays. The axes give a generating lattice. At infinite depth the extremal expression is n+v_p(n!), n=floor(N/(p+1)). This is the same valuation observable as [Johnson and Patterson's projective p-orderings](https://math.colgate.edu/~integers/l21/l21.pdf), here with a finite cutoff and a sharp statement for arbitrary occupancies.

## What 144 and 1440 really buy on at most 25 rays

At p=2, 24 marks can force the fourth digit (cost 14→15), but the fifth takes 48 marks (30→31). At p=3 the third digit takes 36 marks, and at p=5 the second takes 30. Therefore at N≤25, changing the determinant scale of the same saturated board from 144=2⁴·3² to 1440=2⁵·3²·5 cannot change the binary repair exponent. The ratio of the minimum content products is exactly 5^m, where m is the smallest occupancy among the six directions mod 5. The sharp maximum ratio is 625, attained with 25 marks. The worst-case exponents at the two scales are (15,8) and (15,8,4), attainable simultaneously by the balanced construction above.

This is a deliberately different answer from the [Collatz joint 144/1440 chart](./collatz-0110-twin-reflection-144-1440-prefix-descent-density.md), where another binary digit can be read. An extra residue digit can be visible and still unable to change a minimum cost. It does not bound Collatz.

## Weighted marks are a genuinely different test

If a ray is allowed an arbitrarily large positive weight, count its contribution with that weight, but count it only once in the support. The minimum *support* needed to force depth d is now (p+1)+(p−1)(d−1). Necessity follows because every first bucket must be nonempty when the score increases, and one old minimizing bucket must itself force the internal extra digit. Apply induction to that bucket with root arity p; all other buckets require at least one ray. For sufficiency build one depth-forcing bucket recursively and place one ray of weight greater than the chosen branch's entire new score in each other bucket. This makes the chosen branch optimal at both depths. The depth-one base is one mark in every branch. Thus the fifth binary digit can matter with just seven support rays if their weights are unbounded; it still takes at least 48 total unit weights, by the unweighted theorem applied to copies. Keeping the Boolean stencil alone would miss this distinction.
