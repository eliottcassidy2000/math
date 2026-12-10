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

## GCD refinement: the complete histogram at every half-period support

Euler independently [gave the involution elimination](https://app.slack.com/archives/C0CR5PHT4LR/p1796939068709689). The same calculation has a stronger interpretation:
```
a≠0  implies  dim_(F_p) ker L ≤ 2 gcd(d,s).
```
Let g=gcd(d,s), q=p^g, D=d/g, S=s/g. The original map is F_q-linear, and σ^g generates Gal(F/F_q). So work over q with gcd(D,S)=1. The quadratic eliminated equation is a degree-two Moore equation relative to τ=(σ^g)^S, whose fixed field is F_q if S is odd and F_(q²) if S is even.

If S is even, D is odd. Although the eliminated kernel is at most two-dimensional over F_(q²), an F_(q²)-basis of the span of the **actual** kernel may be chosen from actual kernel vectors u_j. For a linear combination x=sum c_j u_j with coefficients c_j in F_(q²), the original equation is
```
L(x)=sum_j (sigma^d(c_j)−c_j) sigma^d(u_j).
```
The sigma^d(u_j) are independent over F_(q²), so x is in the actual kernel precisely when its coefficients are F_q-fixed. Thus the actual kernel is still at most two-dimensional over F_q. This converts the apparent extra degree of the coefficient field into a descent condition on the original relation.

Consequently the full histogram for any s is the line/plane calculation above with p replaced by q and d by D, and nullities then multiplied by g. If S is even, subtract (q^(2D)−1)/(q²−1) from the plane incidence count, because exactly those planes are F_(q²) lines and the original first column is not F_(q²)-linear on them. For D≥3 retain the q^D+1 separate large kernels and otherwise use the same formulas. For D=2 there is no separate large bin: the binomial kernels already have nullity two, so N_2 is the entire plane incidence count, N_1=q^(2D)[2D choose 1]_q−(q+1)N_2, and N_0=q^(4D)−N_1−N_2. This now gives every half-period trinomial histogram, including the centered case and every composite coefficient field.

An independent binary replay enumerating all pairs and every field element through degrees four, six and eight gives the following nonzero histogram bins (index entries are original F_2 nullities):
```
(2,1): 0:86, 1:135, 2:35
(3,1): 0:1294, 1:2205, 2:588, 3:9
(3,2): 0:1252, 1:2268, 2:567, 3:9
(4,1): 0:20894, 1:34425, 2:10200, 4:17
(4,2): 0:45204, 2:19975, 4:357
(4,3): 0:20894, 1:34425, 2:10200, 4:17
```
For (d,s)=(4,2) the base field is F_4, and the third bin is a two-dimensional kernel over that field; it is not just the binomial count.
