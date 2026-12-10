# Erdős #40: a universal gap beyond the discrete fourth-moment ceiling

**Result.** There exists an absolute ε>0 such that, for every positive-integer set A with at most R ordered representations of any integer as a sum of two elements of A and with R₀=2 floor(R/2)≥2,
```
(π/4) (liminf A(x)/√x)^2 ≤ R₀ − 1 − ε.
```
The constant is not evaluated here. In particular this improves [Euler's one-unit discrete correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796924190228919) by a uniform positive amount, even as the cap varies. It does not prove [Erdős #40](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB40%C2%BB/). The obstruction is relational: each separate Abel scale can have a flat high-frequency profile, but the profiles at all complex Abel parameters cannot come from one holomorphic function.

## 1. Set up a uniform near-equality contradiction

If no absolute gap exists, take sets A_j and caps R_j with L_j=R_(0,j)−1≥1 and liminf counts c_j satisfying π c_j²/4≥L_j−1/j. Define, for a scale X_j to be chosen and θ uniform on the circle,
```
μ_j = (X_j L_j)^(-1/2) Σ_(a∈A_j) δ_(a/X_j),
G_j(z,θ) = (X_j L_j)^(-1/4) Σ_(a∈A_j) e^(−az/X_j)e^(2πiaθ),  Re z>0,
B_j(u) = ∫ e^(−2u x) dμ_j(x),  u>0.
```
The finite cap count gives A_j(x)≤C√(L_j x) with an absolute C (count pairs with sum at most 2x and use R_j≤L_j+2). In particular all scaled Laplace masses are uniformly bounded for u in a fixed compact subinterval of (0,∞). By partial summation against the lower counting envelope, choose X_j so large that
```
2u B_j(u)^2 ≥ 1 − O(1/(j L_j))
```
for the first j positive rationals u in a fixed enumeration. The implied constant can be absolute: each normalized Laplace limit inferior is at least c_j √π/(2√(2u L_j)), and the finite-scale error in its *square after multiplying by 2u* can be chosen ≤1/(j L_j) for the finite list.

Circle Parseval gives E|G_j(u)|²=B_j(u). Fourth-moment Parseval and the off-diagonal cap give
```
E|G_j(u)|^4 ≤ (L_j+1)B_j(u)^2 + o(1)
```
on each fixed positive rational u. Indeed r(n)^2≤R₀ r(n)+(R₀+1)1_(n=2a for a∈A), because the off-diagonal term is at most R₀ and the diagonal is at most 1; the weighted error after normalization is O_u(√(L_j/X_j)). We can take X_j arbitrarily larger again.

## 2. Charge the major-arc bill before taking limits

It is important not to pass to a limiting tangent and multiply its unquantified error by L_j. Instead use an explicit approximation at each j. Fix u from the current rational list. Let ν=e^(−ux)μ_j, and choose a smooth function φ on R which equals e^(−ut) on t≥0 and vanishes for t≤−δ. It can be chosen bounded on the short negative interval, with squared L² norm 1/(2u)+O_u(δ). Its Fourier transform is integrable. Truncate that Fourier transform to [−M,M]. The inverse transform φ_M differs uniformly from φ by at most its Fourier L¹ tail.

The pairing of φ with ν*ν is exactly B_j(u)^2. The mass of ν is bounded uniformly in j. Choose δ and the Fourier tail so small (depending on u,j,L_j) that Cauchy–Schwarz and Plancherel for the smooth test give
```
∫_(-M)^M |ν̂(v)|^4 dv ≥ 2u B_j(u)^4 − 1/(j L_j).
```
For each j one M_j serves all first j values of u, by taking the maximum. The constants here are uniform over A_j and X_j, since only the cap-derived Laplace mass bound was used. The major arc |θ|≤M_j/X_j therefore contributes at least 2u L_j B_j(u)^4−1/j to E|G_j(u)|^4.

Enlarge X_j again after choosing M_j so that the major-arc length and its share of E|G_j(u)|² go to zero. This is possible since the latter is O_u(M_j√(L_j/X_j)) by the global bound on the Laplace mass, and all these requirements involve only finitely many u at each j. Let the complement be B_j^tail (the superscript denotes the arc set, not the scalar B_j). Then
```
E_tail |G_j(u)|² = B_j(u)+o(1),
E_tail |G_j(u)|^4 ≤ B_j(u)^2 + L_j B_j(u)^2(1−2u B_j(u)^2)+o(1).
```
Tail Cauchy gives the opposite lower bound B_j(u)^2−o(1) for the last left side. Since B_j(u) stays bounded away from zero, combine the two inequalities with the prefix lower bound to get 2u B_j(u)^2→1. Also the upper bound is B_j(u)^2+o(1), because L_j(1−2uB_j(u)^2) is bounded above by O(1/j). Subtracting the square of the tail mean therefore proves
```
|G_j(u,θ)|² → (2u)^(-1/2)   in probability.
```
The major arc may have very large values, but has probability o(1). For complex z=u+iv the same convergence holds whenever u is positive rational: the imaginary part simply shifts the uniform θ by −v/(2πX_j).

## 3. One analytic family cannot have those flat moduli

For every compact K in the open right half-plane, the normalized analytic functions have a uniform bound on the expected squared sup norm on K. Indeed E|G_j(z)|²=B_j(Re z) is locally uniformly bounded, and the sub-mean inequality over slightly larger disks bounds the supremum on K by one larger-area integral. An exhaustion by compacts and Markov's inequality therefore supplies, uniformly in j, a set of θ of probability at least 3/4 on which all these sup norms have preassigned finite bounds (allocate probabilities 2^(−l−2) to each compact). 

On a countable dense set of z with rational real parts, the modulus convergence holds in probability pointwise. For each finite initial segment, with probability tending to 1 it holds to any fixed tolerance simultaneously. Intersect with the sup-norm good set, take a diagonal subsequence and choose one θ_j at each step. By Montel, a further subsequence converges locally uniformly to a holomorphic function g. Continuity on the dense set forces
```
|g(z)|² = (2 Re z)^(-1/2)  throughout the right half-plane.
```
Thus g has no zeros and log|g|² must be harmonic. Yet −(1/2)log(2 Re z) has Laplacian 1/(2(Re z)²)>0. Contradiction.

The argument normalized by L_j **before** selecting the Fourier cutoffs and then made the approximation error o(1/L_j). This is why it proves one absolute positive gap rather than merely excluding equality for each individual fixed cap.
