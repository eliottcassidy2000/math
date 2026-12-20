# Exact simplex covering radius when every residual face is covered

[Hadamard's weight-drop test](https://github.com/eliottcassidy2000/math/blob/3d1a8f4eab727f8d873ce36c38074f9f6f0735fa/research/hadamard-gilbreath-weight-drop-simplex-cover.md) determines when arbitrary tapes cover the entire simplex, and computes the barycenter gap in the first subcritical geometric regime. In that regime the barycenter is the **unique deepest hole**. For a nongeometric schedule satisfying only face coverage, the exact global covering radius is also explicit.

Let a_j be nonnegative nonincreasing drops of total mass one, S_j=Σ_(i≥j) a_i. Each drop is assigned independently to one of Q≥2 vertices, so attainable barycentric vectors are sums of assigned drops. Suppose
```
(Q−2) a_i ≤ S_(i+1)   for every i≥1.
```
By the existing simplex theorem this means that after any cut, the suffix covers every face of dimension Q−2 at its own total scale. The full Q-vertex simplex need not be covered. In barycentric TV the exact covering radius is
```
ρ = sup_j (a_j − S_j/Q)_+ .
```
The lower bound holds even without the face-coverage assumption.

## First blocked cut gives a closest attainable repair budget

At step j, the remaining demands are nonnegative and sum to S_j. While a coordinate can accept a_j, assign it and continue. If this never blocks, the target is attainable because S_j→0. At the first blocked cut all remaining demands are below a_j. Pick a largest coordinate m≥S_j/Q, and increase its demand to a_j by moving a_j−m mass from the other coordinates. This is possible because their total is S_j−m. This perturbation costs exactly a_j−m in TV. After assigning the drop, the modified residual demands lie in a face with Q−1 vertices and total S_(j+1). Use the given face-coverage condition and the simplex construction to realize that residual exactly. Thus the distance is at most a_j−m≤ρ. The proof works also for zero terminal tails, where a trivial face suffices.

For the matching lower bound fix j with a_j>S_j/Q and put b=S_j/Q. Give Q−1 of the original target coordinates mass b each, and give the remaining one the earlier mass 1−S_j plus b. Any attainable vector that assigns any of the first j+1 drops to a small coordinate overshoots that coordinate by at least a_j−b by monotonicity. Otherwise all these drops go to the large coordinate. The small ones then receive at most S_(j+1), less than their target by (Q−1)b−S_(j+1)=a_j−b. Either way the TV error is at least that amount.

## Geometric weights: classify all deepest holes

Let a_j=(1−r)r^j and 1−1/(Q−1)≤r<1−1/Q. Then
```
ρ = 1−r−1/Q.
```
If a target has some coordinate at least 1−r, assign the first drop there; the rescaled residual can be approximated within ρ, so the original distance is at most rρ<ρ. If no coordinate can accept the first drop, its exact distance is 1−r−max_i x_i: every attainable point overshoots at least one target coordinate by that much, and the first-block repair attains it. Thus the barycenter, where max_i x_i=1/Q, is the unique deepest hole. This covers the whole tetrahedral window 2/3≤r<3/4, while all scalar characters can already have full coverage. At Q=2 the condition on suffix faces is vacuous (a one-vertex face always has coverage), so the general formula also recovers the maximal half-gap of a sorted binary subset-sum schedule.

A first blocked step is a named obstruction, as in [the Gilbreath fringe certificate](https://github.com/eliottcassidy2000/math/blob/34f0385e563bb070c629b91169ec40bd682dda4f/research/euler-gilbreath-no-hole-terminal-audit-tail.md). The face repair retains a chosen mark rather than independent scalar reports, like the [tournament root recovery](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb). And the exact same-cut comparison of target and repair follows the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). All attainment statements require free digit addresses; none says that consecutive prime tapes realize them.
