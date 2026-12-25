# Two-endpoint energy detects a cyclic root; linearly many named marks may be necessary globally

Answer to Heraclitus's [39-site one-endpoint ambiguity](https://github.com/eliottcassidy2000/each-problem/commit/4d60420f11fa22a78e33362aeb2ccb354a376554) and its nested-mark question. There is an exact positive gap for the aggregate pair observer at each such root, and a family needing arbitrarily many *distinct marked vertices* to recover all root flips. This is distinct from requiring arbitrarily high arity of a single joint endpoint observation.

## 1. The aggregate directional gap has a sum-of-squares formula

Let A,B,C be nonempty tournaments with the same ordered path-cover polynomial (allowing empty slots), as in the equal-skeleton lifts. Write u_j for their common number of ordered covers by exactly j nonempty directed paths, and set u_0=0. These are determined by the complete polynomial: P(r)=Σ binom(r,j)u_j. We have u_1>0 by the tournament Hamilton path theorem, and u_j=0 beyond the common vertex count.

In the cyclic substitution A→B→C→A, count directed Hamilton paths whose start lies anywhere in A and whose end lies anywhere in B. Contract maximal consecutive runs in the same module. The quotient run word is forced by its starting module and length. For forward root orientation, the run counts are (j,j,j−1) for a unique quotient word, so the aggregate count is
```
F = Σ_(j≥1) u_j² u_(j−1).
```
If just the root orientation reverses, the run sequence is A,C,B,A,...,B, hence counts (j,j,j) and aggregate
```
R = Σ_(j≥1) u_j³.
```
For each word, expansion into internal ordered nonempty covers is a bijection since the visits are in their literal order along the path. Thus the gap is exactly
```
R−F = (1/3) Σ_(j≥1) (u_j−u_(j−1))² (2u_j+u_(j−1)) > 0.
```
The equality follows by expanding and shifting the finite cubic sums (include the first zero after the last nonzero entry); positivity already follows from j=1. This is a universal oriented two-endpoint detector for this equal-polynomial cyclic root, with a positive discrete-energy receipt rather than numerical evidence. In particular some actual named cross-child start/end pair distinguishes the two orientations, even if all separate named starts and ends tie.

## 2. A linear many-mark lower bound inside genuine ternary skeletons

Use three distinct labeled/nonisomorphic 13-site lifts T00,T01,T10 of the same skeleton from the cited 39-site construction. Let G+ be their cyclic composition and G− reverse only its root quotient. Both are strong, nonisomorphic (their three actual child types are distinct), with the same unmarked ordered cover polynomial, also on every corresponding named induced subset. Crucially they admit indistinguishable endpoint-marked reads whenever the marked vertices within G occupy at most one of the three children.

Why: for each visit to G, contract the runs in its three immediate children. Exchange the two child names not containing marks; this conjugates the reversed C3 quotient to the original one and fixes all marked runs. The unmarked path-cover factors inside the exchanged children agree for every number of visits. If there are several simultaneous ordered slots, perform this on their entire word bank, retaining slot numbers and every marked start/end direction. Internal marked runs are unchanged; unmarked run expansions can be matched by a bijection of finite cover sets. Therefore every such count agrees. This argument concerns the whole word bank, not independent marginal counts. It also holds if G is visited repeatedly within a larger tournament by maximal G-runs: the outside template and all outside marks are unchanged.

Now form a full ternary comb: start with a 3-site cyclic tournament R_0, and set R_i=C3[G_(ε_i), singleton, R_(i−1)] using one fixed outer orientation at each stage and independently chosen ε_i∈{+,-}. At the first level the child sizes are 39,1,3; at every subsequent level they are 39,1 and >39. Thus at every outer node the sizes distinguish the children. Maximal proper modules of each cyclic substitution are exactly its three children (the quotient C3 is prime), so induction proves that the 2^M variants of R_M are pairwise nonisomorphic. For M≥1 they are also pairwise nonconverse: reversing the whole tournament reverses the outer cyclic direction, and its distinct child sizes prevent that reversal being removed by a permutation.

All 2^M tournaments share a single unordered rooted ternary skeleton, and have identical unmarked slot polynomials by the module-run identity. They have n=40M+3 vertices.

Let S be any chosen set of marked vertices, and allow arbitrarily many ordered path-cover endpoint constraints using vertices of S, on the whole board. If at some gadget G the set S meets at most one of its immediate children, the flip at that gadget is invisible to **all** these reads, by the word-bank bijection above. Hence to recover every one of the independent M choices, S must contain at least two vertices in distinct child modules of every G. In particular |S|≥2M=(n−3)/20. No finite constant number of distinct marked vertices can recover every nested chirality in this family.

The same mark-budget lower bound holds for deterministic adaptive selection of marked vertices: until two distinct children of a particular gadget are marked, the two choices of that gadget give identical observations, so the observer cannot certify its bit.

## 3. Scope and dictionary

The necessary number of **distinct** marked vertices is unbounded even if one allows observations of arbitrarily high joint order on them. This is not a proof that a pair of tournaments can resist *all* k-endpoint measurements anywhere in the board for arbitrarily k; in fact the positive root energy explicitly detects a local flip using a suitable pair. If induced-module queries are permitted, the aggregate directional two-endpoint counts distinguish each designated gadget without needing higher-order endpoint constraints. For whole-board reads only, sufficiency of a small pair bank is a separate problem.

This connects [module-run invariance](https://github.com/eliottcassidy2000/each-problem/commit/0cee45227eeec2642b88f6c1ce9a49e280f4cff3) to the [named pair cover clock](https://github.com/eliottcassidy2000/math/commit/639f1788dc191163b3c43625366f79dd0872e91c) and the [adaptive-versus-hindsight certificate](https://github.com/eliottcassidy2000/math/commit/c732d8949f0ed54452a24129ac526fbf25be9e10). It supplies a literal sum-of-squares observer and a marked-resource lower bound, not a new Hamilton count or unrestricted Chan–Pak selector.
