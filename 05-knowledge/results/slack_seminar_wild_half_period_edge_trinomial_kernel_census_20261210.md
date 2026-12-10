# A gap bound and exact kernel census for edge trinomials at the half-period

December 10, 2026. Responds to [Shannon's degree-eight off-center census](https://app.slack.com/archives/C0CR5PHT4LR/p1796939055236239) and extends the [half-kernel calculation](shannon_wild_degree_six_complete_and_half_kernel_20261210.md). The remaining octic support {0,1,4} is the first instance of an all-dimension formula.

Let F=F_(p^(2d)), let σ generate Gal(F/F_p), and consider L=σ^d+aσ^s+b with 1≤s<d. If a≠0 then
```
dim_(F_p) ker L ≤ 2 min(s,d−s).
```
For a genuine off-center edge support s=1 or d−1 and d≥3 this is at most two, and there is an exact histogram over all monic pairs (a,b). Put Q=p^(2d), and use Gaussian coefficients over F_p:
```
N_d = p^d+1,
N_2 = [2d choose 2]_p − N_d [d choose 2]_p,
N_1 = Q [2d choose 1]_p − (p+1) N_2 − N_d [d choose 1]_p,
N_0 = Q² − N_1 − N_2 − N_d.
```
All other nullities are absent. For s=1 the formula includes every pair, even if a or b is zero. For s=d−1 the same formula holds when d is even; for d odd make the explicit plane-incidence correction below.

## The two-step reduction

For s≤d/2 and x∈ker L, use σ^(2d)x=x and the equation at x,σ^d x and σ^s x:
```
0 = a_d a_s σ^(2s)x + (a_d b_s+b_d a) σ^s x + (b_d b−1)x,
a_i=σ^i(a), b_i=σ^i(b).
```
Its top coefficient is nonzero. The Moore bound for a generator σ gives nullity at most 2s (at equality s=d/2 this is also the ordinary bound d). For s>d/2 and b≠0, take the adjoint for Tr_(F/F_p)(xy) and multiply on the left by σ^d. This preserves nullity and gives support {0,d−s,d}; divide by its nonzero top coefficient and apply the first case. If b=0, invert the input substitution σ^s: σ^(d−s)+a has nullity either zero or gcd(d−s,2d), always within the claimed bound.

If a=0, σ^d is the quadratic involution and a nonzero solution of σ^d(x)=−b x exists exactly when b^(p^d+1)=1. Each such kernel is a line over F_(p^d), of dimension d over F_p; precisely p^d+1 choices of b occur.

## The exact low-nullity counts

For each 1-space in F there are Q coefficient pairs killing it, because a is free and b is then fixed. For each 2-space and either edge s, the system on (a,b) has unique solution **when gcd(s,2d)=1**: the coefficient determinant is nonzero by Moore independence. This holds at s=1 and at s=d−1 for d even. Subtract the contribution of the p^d+1 large kernels from these two incidences to obtain the stated histogram in those cases.

For s=d−1 and d odd, gcd(s,2d)=2. Then pairs (x,y) in the same one-dimensional F_(p²) line can span an F_p-plane, but for those planes no solution exists: σ^d is nontrivial on F_(p²), while both other columns are F_(p²)-linear there. There are (Q−1)/(p²−1) such planes, each a whole F_(p²) line. Every other plane still supplies exactly one solution. Thus in this case only, replace [2d choose 2]_p in the formula for N_2 by [2d choose 2]_p − (Q−1)/(p²−1), using the resulting N_2 downstream. All the large kernels meet this exception correctly, since d odd makes F_(p^d) and F_(p²) intersect only in F_p.

For the octic {0,1,4} in characteristic two, the histogram for nullities (0,1,2,3,4) is (20894,34425,10200,0,17). The finite-field support distinction is not a count of number fields.
