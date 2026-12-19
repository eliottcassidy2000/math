# The integer branching loss is quadratic in the distance to an integer

[Hadamard's two-level branching obstruction](https://github.com/eliottcassidy2000/math/blob/ea7b2edf03a40732e4f2183c9a1c2d6517f879a3/research/tree-broadcast-integer-branching-price-for-worst-history-tilts.md) proves a strict loss when the continuous branching optimum b_c is not integral. Its loss has the sharp quadratic scale in the distance to the integer lattice. There is also an exact two-variable reduction of the collar optimization.

Use the positive asymmetric broadcast assumptions of that note. Reflect the signs so the maximum derivative of f is at x*>0. On the positive half-line f(x)/x has its unique maximum a at s>x*, with a=f(s)/s=1/b_c. Assume d≥ceil(b_c); set Γ=f(+∞), M=dΓ, and δ=dist(b_c,Z). In particular s<M. The best two-level collar ratio is
```
R2 = sup f(sum_i f(y_i)) / sum_i y_i,
     y_i in [0,M], sum_i y_i>0, i=1,...,d.
```
A whole collar is a weighted average of these single-group ratios, and zeroing the other groups shows the suprema coincide.

There exist explicit c_-,c_+>0 depending only on the channel and d such that
```
c_- δ² <= a² - R2 <= c_+ δ².
```
The constants can be kept uniform on compact channel families where the positive maximizing field stays away from 0 and remains nondegenerate. Thus rounding b_c upward by a whole branch is a sufficient witness construction but can overstate the *two-level* loss. Iterating this quantitative collar still gives only a necessary witness-count base, not the true integer optimum over arbitrary depth.

## Lower bound

Extend Δ(y)=a−f(y)/y continuously to 0. The unique tangency is nondegenerate: f''(s)<0 since s>x*, so Δ''(s)=−f''(s)/s>0. Consequently there exist strictly positive C0,C1 with
`C0(y−s)^2 <= Δ(y) <= C1(y−s)^2`
on [0,M]. They can be taken as the minimum and maximum of Δ(y)/(y−s)^2 after extending at s.

For one group put t=sum y_i, x=sum f(y_i), and ε=a²−f(x)/t. Then
```
εt = a sum_i y_i Δ(y_i) + x Δ(x).
```
Since f(x)/x≤a, if ε≤a²/2 we get x/t≥a/2. Thus
`|x−s| <= sqrt(2 ε/(a C0))`.
Let k count the large y_i≥s/2; the sum of small inputs is at most 4 ε t/(a C0 s²). On the large inputs the sum of squared deviations from s is at most 2 ε t/(a C0 s). With ρ=max|f'| and t≤dM this implies
```
|x−k a s| <= ρ sqrt(2 d² M ε/(a C0 s)) + 4 ε dM/(C0 s²).
```
Indeed f is ρ-Lipschitz on the large inputs and bounded by a y on the small ones. Combining the two deviations and ε≤a²/2 gives δ a s ≤ H sqrt(ε), where
```
H = sqrt(2/(a C0)) + ρ sqrt(2 d² M/(a C0 s)) + 4 a dM/(sqrt(2) C0 s²).
```
If ε>a²/2 use δ≤1/2 instead. Therefore one may take c_- = min{(a s/H)^2, 2 a²}. This argument specifies what a near-equality collar must preserve: nearly all mass is in entries close to s, and their count must be close to b_c.

## Matching upper bound for the two-level loss

Put k=nearest integer to b_c, take k inputs equal to s, and set all others to zero. Then x=k a s, t=k s, and the achieved ratio is a f(x)/x. Its loss is a Δ(x) ≤ a³ C1 s² δ². Thus c_+=a³ C1 s² is valid. At integer b_c the same construction is exact.

## Exact finite-template optimization

To calculate R2 more tightly, optimize the inner sum x at a fixed t. The function f is strictly convex on [0,x*] and strictly concave on [x*,M]. A maximizing vector cannot have two entries strictly between 0 and x*: a small opposite shift preserving t improves one of the two directions by strict convexity. Collect all entries at least x*, including endpoints, and average them; concavity does not decrease x. It follows that an optimum has k copies of a common y∈[x*,M], at most one residual z∈[0,x*], and zeros. Here k ranges from zero to d, and z must be zero when k=d. Accordingly the exact R2 is the maximum, with the zero-input limit included, of
```
f(k f(y)+f(z)) / (k y+z).
```
For k=0 only the residual is present. Its continuous origin value is f'(0)^2. The optimization uses whole group sizes, not fractional children, and no optimization over d² unrelated grandchild entries. It is analogous to retaining the actual branch split rather than its aggregate in the [named leaf bank problem](https://github.com/eliottcassidy2000/math/blob/763acc794ff3ef038fe825fe564918c81bb68fee/research/heraclitus-tree-broadcast-optimal-deterministic-leaf-banks.md). The relaxed group fields range over a real interval as in the original collar bound; an optimizer here is not necessarily a realizable boundary with the fewest physical leaves.
