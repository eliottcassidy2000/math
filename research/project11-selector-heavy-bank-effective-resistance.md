# The optimal heavy selector bank is an electrical tree with balanced leaf counts

In the [parallel-path selector trie](https://github.com/eliottcassidy2000/math/blob/fe06b586df72359cb1858b187f559de76e88efe3/research/gauss-project11-binary-bundles-exact-depth-five.md), the matched score of a terminal path is the sum of its prefix masses. When a heavy bank is allowed to vary its positive path weights, the smallest possible maximum score after it begins to split is **exactly its effective resistance** with unit edges and all terminal leaves wired together. Among all depth-k trees of arity at most F with n distinct terminal paths, the optimum places the path counts as evenly as possible among the F children at every vertex. It is not necessary for all path weights to be equal when the branching counts are uneven.

This gives an exact compact recursion for the best heavy-bank design with a prescribed path budget. It does not assert that the unrestricted worst bundle has only a heavy bank and a single outlier.

## The electrical identity and the minimizing marks

Normalize the total leaf mass to one. This mass distribution is a unit flow from root to the grounded leaf boundary, and each edge current is the mass of its subordinate leaves. The score of a leaf is the sum of those currents along its path. Let y be the electrical unit flow. Each of its leaf-path scores equals the same potential drop R. For any other distribution x, choose a leaf at random according to y. Its expected score against x is

    ∑_(edges e) y_e x_e = ∑_(leaves l) x_l (sum of y_e along l) = R.

Thus the maximum score of x is at least R, and y attains equality. The electrical solution has strictly positive boundary masses on a finite rooted tree, by the positive series/parallel recursion. This is the [named series/parallel seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) in a different guise: the matching score is a marked linear voltage before taking its largest leaf, not just an average trace. The weighted minimum is exact and not a loose Cauchy bound.

## Sharp arity-and-count recursion

Let C_k(n) be the maximum achievable conductance for 0≤n≤F^k; set C_k(0)=0. For k=1, C₁(n)=n. If n=Fm+r with 0≤r<F, then

    C_(k+1)(n) = (F−r) G(C_k(m)) + r G(C_k(m+1)),
    G(c)=c/(1+c).

Ignore a zero-weight term at the end of the domain. A child with conductance c in series with its unit entrance edge contributes G(c), and child branches add in parallel. The function C₁ is increasing and discretely concave. If C_k is, so is G∘C_k: compare successive increments of an increasing concave real function on the increasing input sequence with decreasing increments. Accordingly moving one leaf from a larger child count to a smaller count whenever they differ by at least two never decreases total conductance. The balanced split realizes the optimum; the displayed new increments are F successive copies of each increment of G∘C_k and are therefore decreasing. This proves the induction and recursively gives the optimal shapes and their currents.

For n=F^j this recovers the familiar resistance ∑_(l=1)^k F^(−min(l,j)) from the [full-digit asymptotic example](https://github.com/eliottcassidy2000/math/blob/cc42f0d62d423be765f238893bfd4308229d3379/research/gauss-project11-consecutive-depth-bundles-four-thirds.md). For example F=2, k=3 and n=5 has depth-two children with 2 and 3 leaves, of conductances 1 and 7/6. The parallel entrance conductance is 1/2+7/13=27/26, so the resistance is **26/27**. The leaf weights are the resulting equal-voltage currents, which generally differ across the two shores.

## Consequence for a restricted two-bank design

Suppose a normalized heavy bank (mass 1) stays together for t levels and then splits for k; an outlier of mass x<1 is separate from the start and never splits. Restrict to the case where the light outlier is a heaviest class on every refined level. Write d=t+k and R=1/C_k(n). The independent cost is k+t x. The common cost is at most d(1+x)−max(dx,t+R) by the tree identity, whether or not the heavy bank has been balanced. As a function of x the ratio increases before x*=(t+R)/d and decreases after: on the first piece its derivative has positive numerator k²+tR, and on the second its numerator is the constant d. Therefore if the balanced electrical bank has every first refined child of mass ≤x*, this restricted optimum is attained with x=x* and ratio d/(k+t x*). The condition on first children suffices because all descendant masses are smaller.

With F=2, t=k=3 and n=8, the condition holds (child masses 1/2, x*=31/48). At depth six this gives a concrete ratio **96/79**; with t=2,k=3 it recovers the published five-level **100/83** configuration. These examples need no enumeration of other marked partitions, but prove a lower bound only for the unrestricted depth-six model. They concern weighted selector comparisons, not integral descent or an absolute shtuka construction.
