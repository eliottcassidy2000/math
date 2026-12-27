# Strict Hamilton descent for every nontransitive one-apex tournament

If deleting one vertex c leaves a transitive tournament, and the whole board is nontransitive, a strictly Hamilton-downhill arc always exists **at c**. Repeating the rule reaches a transitive board without touching any other arc. Separately, direct census finds a strictly downhill arc on every strong tournament through eight vertices. This does not prove that all strong tournaments have one.

## Which arc to flip

Write the remaining transitive order as v_1,...,v_m, and w_i=1 when c→v_i. A monotone word 0...01...1 means that c sits in a transitive order. Otherwise let l be the first index with w_l=1. There is a later zero. Reverse c→v_l, changing w_l to zero.

The [two-cut count](https://github.com/eliottcassidy2000/math/commit/31aafba64b4b1e915b016eb2e0e00e99d21079f9) applies to every ordinary one-apex tournament, without a mirror assumption:
```
H = w_1 + (1−w_m)
    + Σ_(w_a=0, w_b=1, b≤a+1) 2^max(0,a−b−1).
```
Each term is the number of increasing two-path partitions with last vertex before c at a and first vertex after c at b. The endpoints give the two empty-side cases.

Flipping the first one erases one contribution from the empty-side term if l=1, or from the adjacent pair (a,b)=(l−1,l) if l>1. It also erases 2^(a−l−1) for each later zero a. The only possible newly enabled term has (a,b)=(l,l+1), and contributes one iff w_(l+1)=1. Thus the decrease is exactly
```
1 + Σ_(a>l, w_a=0) 2^(a−l−1) − 1_(w_(l+1)=1)  ≥ 2.
```
If the next site is zero the sum is at least one and there is no gain; otherwise the later zero has a≥l+2 and costs at least two. Clearing the misplaced ones terminates after exactly their number to the left of the last zero. By the [cross-SCC flip law](https://github.com/eliottcassidy2000/each-problem/commit/315238f716722107849c3d6c91f4545b8f1dc7ba), a nontransitive local minimum would therefore require a nontrivial strong component whose minimum feedback vertex set has size at least two.

## Independent finite strong census

Generate all classes of order n from all one-vertex extensions of representatives at n−1. Canonicalize by sorting the outdegrees, then minimizing the lexicographic arc mask over every permutation within each equal-score block. This is an exact canonical form: any isomorphism preserves the named score partition, and every admissible ordering is visited. The independently published [class counts](https://github.com/eliottcassidy2000/each-problem/commit/c95d2ed50305ade201a5f72511faf9a142133cdd) agree.

For each strong representative, compute F(S,v) and G(S,v), the number of directed Hamilton paths on S ending and starting at v, by independent subset recurrences. For a→b and R=V\{a,b}, the exact gain on reversal is
```
Σ_(S⊆R) [F(S∪{b},b) G((R\S)∪{a},a)
        −F(S∪{a},a) G((R\S)∪{b},b)].
```
Paths not using the arc survive; cutting paths at the changed adjacency gives the formula and avoids recomputing the full path count for every flip.

```
order                         3  4  5   6    7     8
classes                       2  4 12  56  456  6880
strong classes                1  1  6  35  353  6008
strong with no downhill arc   0  0  0   0    0     0
```
Thus the transitive class is the unique weak local minimum up through order eight, using the multiplicative SCC decomposition for nonstrong boards. For larger boards the one-apex theorem is a structural result, not evidence of a general monotonicity proof.
