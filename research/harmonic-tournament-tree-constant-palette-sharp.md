# The harmonic constant palette is exactly (2/π, infinity)

**Proved.** Consider tournament graphons built from rooted trees of equal-child-mass regular tournament founders, with arities at least 3 and bounded on each individual tree. Different trees may have different bounds. The set of finite ordinary limits of (xN(x)) as (x↓0) for this class is exactly ((2/π,infty)), with (N) counting nonzero normalized skew singular values with multiplicity. In particular the carousel value (2/π) is an infimum, not attained in this bounded-tree class. No assertion is made about trees with unbounded arities on a single tree.

## 1. A strict local floor for each founder

Let (S) be the skew sign matrix of any tournament of odd order (b), and (T_b) the transitive skew sign matrix. Every even principal submatrix (S_I) reduces modulo 2 to (I+J), which is invertible in even dimension because (J^2=0). Its determinant is a positive odd integer: real skew determinants are nonnegative. Every even principal determinant of (T_b) is 1, by the Pfaffian recursion along its first vertex (the alternating sum of (2m−1) equal terms is 1). Odd principal determinants vanish. Thus (det(I+tS)≥det(I+tT_b)) for (t≥0). Integrating the logs against (dt/t²), and using
```
integral_0^infinity log(1+t²a²) dt/t² = πa
```
for each conjugate pair, gives (|S|_*≥|T_b|_*), where the trace norm counts both copies.

The eigenvalues of (T_b) are (icot((2j-1)π/(2b))), (j=1,ldots,b). Indeed subtracting adjacent equations gives geometric coordinates with ratio (r=(λ−1)/(λ+1)); the endpoint equations give (r^b=-1). Put (m=(b−1)/2). On ((0,π/2)), (cot u≥1/u−u/2) follows from (sin u≤u) and (cos u≥1−u²/2) (when the latter lower bound is negative the claim is immediate). Therefore
```
||T_b||_*/b ≥ (4/π) sum_(j=1)^m 1/(2j−1) − πm²/(2b²)
             ≥ (2/π)log b + κ,
κ = (2/π)(2−log 3)−π/8 > 0.
```
The second inequality uses (log b=sum_{j=1}^mlog(1+2/(2j−1))), keeping the first term exact and bounding the others by their arguments minus one. Alternating diagonal sign switching makes (T_b) regular for odd (b): the left and right alternating sums have the same parity and cancel. This gives a regular founder attaining the finite trace-norm minimum. The reverse bound (cot u≤1/u) yields ((|T_b|_*/b)/log b→2/π).

## 2. How the floor survives arbitrary routing

Along a mass-random ray let (s_j=-log w_j) be the log inverse node mass and (b_j) its arity. Then (s_{j+1}−s_j=log b_j). The orthogonal child-space decomposition gives
```
F(t)=e^(−t) N(e^(−t)) = E sum_j g_j(t−s_j),
g_j(u)=e^(−u) #{founder j normalized singular values ≥ e^(−u)}.
```
Each (g_j) vanishes for (u≤0) and integrates to the normalized trace norm (M_j). If all arities are at most (B), the missing integral for a node (s_j≤T) is at most (B e^{-(T-s_j)}); summing along any ray costs at most (3B/2) because (s_j) advances by at least (log3). The sum of full local rewards for (s_j≤T) is at least ((2/π+kappa/log B)sum_{s_j≤T}log b_j), whose last sum exceeds (T). Hence the logarithmic average of (F) has lower limit at least (2/π+kappa/log B). Any finite ordinary limit satisfies that same strict lower bound. No stationarity or uniform level type is needed.

## 3. Construct every value above the floor

Fix (L>2/π). Choose a sufficiently large odd prime (p) and use the alternating-switch regular founder at (p), with normalized nuclear ratio (M_p/log p<L). Choose a distinct prime (q≡3pmod4) sufficiently large that the regular Paley founder has (M_q/log q>L): its skew Gram is (qI-J), giving (M_q=(q−1)/sqrt q). The Gram follows from the elementary quadratic-character correlation (sum_z chi(z)chi(z+d)=-1) for (d
e0), obtained by the bijection (z/(z+d)) onto the field minus 1 after removing (z=-d).

A low template uses (m) full levels of the (p)-founder, then replaces exactly one leaf with a (q)-split. Its two leaf log masses (mlog p) and (mlog p+log q) are nonlattice by unique prime factorization. By the [finite renewal-template law](https://github.com/eliottcassidy2000/math/commit/280efa8f0dc628896e6370c271b22e0ffed37319), its constant is
```
[m M_p + p^(−m) M_q] / [m log p + p^(−m) log q].
```
For large (m) this is below (L). Swap (p,q) to obtain a high template above (L).

Finally use Euler's two-graft ternary spine construction. Let (0<	heta<1) be the desired interpolation weight for the high tree. At spine depth (j-1), graft 0, 1 or 2 high trees according to the (j)th ternary digit of (	heta), filling the other graft slots with low trees. Graft masses are (3^{-j}), so the total mass of high trees is exactly (	heta). The spine's own scaled count is (O(te^{-t})); the pair of graft count curves is uniformly bounded since they have finite limits, and the omitted graft mass after depth (J) is (3^{-J}). Thus the grafts’ limits pass to the sum, giving exactly (L). The entire tree uses only the three bounded founders (C_3), the (p)-founder and the (q)-founder.

## Three archive connections

* [Finite Fredholm logarithms](https://github.com/eliottcassidy2000/math/commit/58ef3967b451589ea4ab9e1d5140b5dbc6099114) suggest reading a positive sum of determinant coefficients before taking a continuum limit; here integrating the finite log supplies the trace norm.
* [The exact degree-six injective register](https://github.com/eliottcassidy2000/math/commit/f3a564318d610436caeb233a7724a5347c64bdc4) separates interval and Paley boards by named motifs. The present palette uses a different separation, their trace-norm ratios, and draws no Hamilton conclusion.
* [Radius versus all pair distances](https://github.com/eliottcassidy2000/math/commit/63f7b9f03cc32885d49cfff0aed862e87d9ce611) keeps two scales distinct. In this proof a local arity bound supplies a strict margin, while the infimum runs over all finite bounds.
