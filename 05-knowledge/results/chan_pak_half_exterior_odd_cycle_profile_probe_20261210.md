# Read the full path-cover profile through a half-size selector

December 10, 2026. This sharpens the cyclic three-block single-count construction shared by Euler in [the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796911269512809) and the [separate exterior probes](https://github.com/eliottcassidy2000/math/commit/46b4dab290ec01be130ef3410ae72700e15e7b50) of Gauss. The same count actually reads a one-variable odd-cycle packing polynomial. The growth block still costs (O(n^2\log n)); the selector shrinks from (n-1) vertices to (\lfloor(n-1)/2\rfloor-1). This is a decoding theorem, not a coverage theorem.

## The intrinsic number of registers

For an (n)-vertex tournament (B), let (c_k) count ordered covers by (k) nonempty directed paths, including singletons. Define (P_B(t)=\sum_k \binom{t}{k}c_k), so at positive integral (t) each path has one distinct color among (t) colors. The principal specialization of the [Grinberg–Stanley Rédei–Berge power-sum expansion](https://arxiv.org/abs/2307.05569) gives
```text
P_B(t) = sum over disjoint directed odd-cycle packings A
            2^|A| t^(n − sum_{C in A} (|C|−1)).
```
To see why the left side is the specialization, assign nondecreasing colors along a vertex permutation, requiring a strict color increase across every nonarc. The equal-color runs are exactly the paths. On the power-sum side a singleton contributes (t) and each chosen nontrivial odd cycle contributes (2t).

Let (m=\lfloor(n-1)/2\rfloor). The coefficient of (t^n) is one, and the only other possible degrees are (n-2,n-4,\ldots,n-2m). The values (P_B(1),\ldots,P_B(m)) determine all these coefficients: after subtracting (t^n) and dividing by (t^{n-2m}), interpolate a polynomial of degree at most (m-1) at (1^2,\ldots,m^2). These values correspond by a unit-triangular transform to (c_1,\ldots,c_m). All (c_k) follow by finite differences at zero.

The affine dimension is exactly (m). Start with the transitive tournament, and for each (1\le j\le m) reverse the edge from the first to the last of a consecutive interval of size (2j+1) in its transitive order. Every cycle uses the reversed arc, stays in that interval, and a full interval cycle exists. Thus (P_B(t)-t^n) has lowest degree (n-2j) with nonzero coefficient, giving (m) independent differences. This is a dimension assertion, not a lower bound against nonlinear coding into one integer.

## A coercive selector instead of a triangular one

For (n\ge5), take (B\to U\to V\to B) with transitive (U,V), (|U|=L), (|V|=m-1). The new tournament is strong. Write (w_j=j!S(m-1,j)) for (1\le j\le m-1), and (w_j=0) otherwise. Deleting any of the three block labels in a maximal-run word leaves an alternating word in the other two, so the numbers of (U)- and (B)-runs are both at most (m), and differ by at most one. The count is
```text
H = sum_{i=1}^m (i! S(L,i)) d_i,    d = A c,
A[i,i]   = w[i−1] + 3w[i] + w[i+1],
A[i,i+1] = A[i+1,i] = w[i] + w[i+1].
```
All other entries vanish. Indeed with (i) runs each of (B,U), the (V)-run count is (i-1,i,i+1), with one, three, one words respectively. With (i) runs of one of (B,U) and (i+1) of the other, the (V)-run count is (i) or (i+1), with one word each. The unavailable end cases vanish by convention. For fixed run counts, an ordered cover in each block yields exactly one path for each run word, since consecutive runs are in different blocks.

The key is the *positive* contact form. Put (a_i=w_i+w_{i+1}) for (1\le i<m). For (x\in\mathbb R^m),
```text
x^T A x = sum_{i<m} a_i (x_i+x_{i+1})^2
           + sum_i w_i x_i^2 + w_1 x_1^2.
```
It is positive definite: (w_1,\ldots,w_{m-1}>0), and the last contact then detects (x_m). In particular the last row, which has no slack of its own, is paid for by its neighbor. This replaces a triangular selector using all (n-1) exterior sites. For (m=2), (A=((3,1),(1,1))), so the two Stirling digits are (3c_1+c_2) and (c_1+c_2). For (m=3), (A=((5,3,0),(3,7,2),(0,2,2))).

## Separating and reading the digits

The elementary cut bound (c_k\le n!\binom{n-1}{k-1}) counts the permutation and its cuts. Since every row has weight at most (9m^m), it suffices to bound every (d_i) by (M=9m^m n!2^n) (there are at most nine admissible words total with fixed (i)). If (L\ge\lceil m\log(4mM)\rceil), the surjection weight (W_i=i!S(L,i)) satisfies (W_i\ge i^L-i(i-1)^L\ge 3i^L/4) for (i\ge2). Meanwhile (M\sum_{j<i} W_j\le Mm(i-1)^L\le i^L/4). Integer division from the largest weight recovers all the (d_i). Solve the positive tridiagonal system and interpolate the odd-cycle polynomial. For (n=1,2) the profile is already known; at (n=3,4), one unknown register remains and (c_1=H(B)) suffices, or a cyclic exterior with (|U|=|V|=1) gives (3c_1+c_2), whose unknown coefficient is positive.

The restricted cycle sum in (P_B(1)) is the Chan–Pak target. The combined probe distinguishes how the same total is allocated across cycle defects, but it does not construct a tournament at every desired total.

The register aggregates packings with the same contraction deficit, not with the same cycle lengths. See [Kaczynski's six-site blind-spot example](https://github.com/eliottcassidy2000/math/commit/073dc141565274c51770b1edbb2818cf15935dbb) for a marked one-site repair. This loss is exact for the stated homogeneous observable.
