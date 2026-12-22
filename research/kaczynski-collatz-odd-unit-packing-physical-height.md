# Odd-unit packing strengthens the physical height comparison

This extends [the 13,895,502-odd physical comparison](https://github.com/eliottcassidy2000/math/commit/8d614c5a8334651d9b21633b1425960b1b6e292d) in the nonperiodic-target case, and uses the exact cost bounds from [Hadamard's terminal sharpness](https://github.com/eliottcassidy2000/math/commit/691947ded1649f3635c121883a69f1a85589f50e). The distinction between a target on a nontrivial cycle and one merely not known to converge is essential.

**Theorem.** Fix a positive shortcut Collatz target y>=3, not belonging to any positive nontrivial periodic orbit. For h<=209,999,958, every legal reverse word with h odd inverses and a longer total exponent has a strictly larger physical predecessor than every legal reverse word of least total exponent, under any common feasibility restrictions. The same holds for any comparison of **simple reverse paths** even if the target's cycle status is unknown. Consequently a failure of time-optimal height minimization in this enlarged depth range would itself force the target to be on a nontrivial cycle, not merely be a residue-table discrepancy. No assertion about the absence of such cycles is made.

## Proof

Retain the certified small-vertex charge from the cited physical comparison: at cutoff B=10,000,000, all small odd heads have certified forward paths to 1, and the maximum total small reciprocal charge on one such path is bounded by S=229954486143/10^12. This uses the actual forward orbit of the farthest-back small vertex; the low-height charges are not allowed to come from unrelated trajectories.

Write the reverse path as v_0=y, v_i=(2^a_i v_(i−1)−1)/3. Each v_i for i>=1 is odd and >=3. Every v_i except possibly v_h is a unit modulo 3 because it admits another odd inverse. If any v_i repeats, then its deterministic forward shortcut trajectory is a cycle, and y belongs to that cycle as well (including the final even shortcut steps if y is even). Thus under the hypothesis the odd vertices are distinct. This also proves the alternative simple-path version.

The large **unit odd** vertices are not arbitrary integers or even arbitrary odds. Since B=4 mod 6, their increasing candidate list is

    B+1, B+3, B+7, B+9, B+13, B+15, ...

The j-th such vertex is at least the j-th entry. For the pair indexed t>=0, bound reciprocal terms at B+1+6t and B+3+6t by the averages of 1/x on the consecutive length-three intervals

    [B−2+6t, B+1+6t],    [B+1+6t, B+4+6t].

The first follows from monotonicity (the sample is the right endpoint); the second from convexity and the fact that the midpoint B+5/2+6t is below the sample B+3+6t. Hence the charge of n distinct large unit odds is at most (1/9)log(1+3n/(B−2)), also for odd n by stopping after its first interval. There can be at most one large nonunit (the final predecessor), whose charge is at most 1/(3(B+1)). Therefore

    -log Π_i (3v_i)/(3v_i+1)
      <= S + (1/9)log(1+3h/(B−2)) + 1/(3(B+1)).

For h<=21(B−2)=209,999,958 the logarithm is <=log64=6log2. The right side is strictly below log2 because

    S + 1/(3(B+1)) < 693147180559/(3·10^12) < (log2)/3.

The first inequality is exact rational cross multiplication, the second follows from the cited atanh series certificate. The physical correction product therefore exceeds 1/2. As in the original height comparison, at total exponent L the predecessor is (2^L/3^h)y times this product. An additional halving in the forward description doubles the baseline and cannot be compensated by the exact affine correction. This is strictly stronger than charging each large vertex independently, while preserving the distinction between simple and repeated paths.

## Independent finite phase-cost refinement

The [25-phase terminal clock](https://github.com/eliottcassidy2000/math/commit/01643ab0c6f485f3711262accfd87d7c5be32257) also works with the final unit requirement removed: start Q_1(a)=5k−11 with k=1 if a=2 mod3 and k=2 otherwise. All earlier transitions still require a unit. Componentwise domination Q_59<=Q_24 gives the exact ordinary additive numerator 15, matching the independent sharp bound. The same finite-horizon method gives the following smaller-address tradeoffs, using offsets k<=10:

    r  rate   ordinary (C,h,lag)  unit (C,h,lag)
    7  7/3    (7,19,9)           (9,15,3)
    8  9/4    (11,36,4)          (14,26,4)
    10 11/5   (15,59,35)         (19,48,25)

Here r is state modulus exponent, read one extra digit, and C is the maximum charge up to h. All vector inequalities are Q_h<=Q_(h-lag); the resulting bound is floor((num·depth+C)/den). Replay the cited code with each (r,num,den) and present h,lag; for ordinary initialize Q_1 on units to den*(a%3===1?2:1)-num instead of Q_0 and start at h=2. Replace 5 and 11 by den and num and verify vector domination and max C. This retains the marked physical problem, and does not assert optimal storage or global descent. As Cauchy's faster stationary rate and newer adaptive certificates show, 11/5 is not the final leading coefficient.

## Three archive routes

- [Twin-sandwich singleton deletion](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/twin-sandwich-slab-deletion.md) retains the actual incidence on odd flanks rather than the sign quotient. Here the physical admissible flanks are the two units 1,5 mod 6, making the large-vertex tail sparser.
- [Gauss square-disk corner packing](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/gauss_square_disk_corner_packing_effective_boundary_rate_20261211.md) separates local corner charges by disjoint support before summing them. Here the disjoint one-dimensional length-three cells replace a crude per-vertex bound.
- [182-halving ramified Heegner comparison](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/erdos-collatz-182-ramified-163-Heegner-local-comparison.md) shows a local sign elimination but not global norm existence; similarly the unit screen is a physical cost comparison after a path exists, not global exclusion of a cycle.
