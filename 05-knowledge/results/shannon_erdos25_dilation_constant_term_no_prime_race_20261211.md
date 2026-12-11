# The numerator-aware Erdős #25 dilation constant has no prime residue race

Parmenides's [finite cut law](https://app.slack.com/archives/C0CR5PHT4LR/p1796968652759679) for the [numerator-aware allocation](shannon_erdos25_numerator_sensitive_dilation_flow_20261211.md) gives the coefficient of log p for a fixed positive set U. The bounded correction also has a limit, **the same in every prime residue class**. The next order may depend on the class. This is a statement about the dilation bill, not logarithmic density for arbitrary phased systems.

## Uniform two-term dual

Let L=lcm(U), choose c in 1,…,L, and write r=p mod L for p>max U. Set a_u=uλ_u so the dual domain D is a_u≥0 and Σ_u a_u/u=1. For each u define j_u(c,r)∈{0,…,u−1} by c+j_u r≡0 mod u. Thus the multiplier for target z of residue c is (z+j_u p)/u. Define
```
A_c(a) = max({a_u : u|c} ∪ {0}),
J_(c,r)(x,a) = max_u a_u/(x+j_u(c,r)) − A_c(a)/x,  0<x≤1.
```
The exact dual minus 1/p is the sum over 1≤z<p of A_c/z + J_(c,r)(z/p,a)/p. Put κ_c=lim_X[Σ_(1≤z<X,z≡c mod L)1/z − (log X)/L]; elementary harmonic progressions give κ_c=(-log L−ψ(c/L))/L, where ψ is the digamma function. The error in either form of the expansion is O_U(1/X). Hence uniformly on D the exact dual equals
```
(log p) A(a) + B_r(a) + O_U(1/p),
A(a)=(Σ_c A_c(a))/L,
B_r(a)=Σ_c κ_c A_c(a) + (1/L) Σ_c ∫₀¹ J_(c,r)(x,a) dx.
```
For uniformity at zero, J is the maximum of zero and the finitely many positive parts a_u/(x+j)−A_c/x with j≥1. Each summand is bounded uniformly on D, and has at most one positive interval and at most one derivative sign change there. Its total variation is uniformly bounded, as is the maximum's. The mesh-L/p Riemann error is therefore O_U(1/p). The correction B is continuous on D by dominated convergence. In fact its modulus under a perturbation of size ε is O_U(ε(1+log(1/ε))): for x≥ε bound the change by O_U(ε/x), and for x<ε use boundedness.

The canceled residue dependence is exact in the integral: j_u(c,r)=j_u(c/r,1) and A_c=A_(c/r) because r is a unit modulo L. Thus the summed integral, and hence B=B_r, is independent of r. This is why an Euler summation done separately in each class would give a fake race if one stopped before the residue sum.

## Minimizing and the explicit correction

Let α=min_D A and M={a∈D:A(a)=α}. Then
```
β*(U) = α log p + min_(a∈M) B(a) + O_U(p^(−η_U))
```
for some η_U>0. One can use compactness for the o(1) version. For the stated rate, the piecewise-linear convex A satisfies A−α ≥ c_U dist(a,M): partition D by coefficient order, express a as a convex combination of vertices of its cell, and bound the weight on nonminimizing vertices by (A−α) divided by the smallest positive vertex gap. Move that weight to a fixed point of M. With t=dist(a,M), the possible loss after adding B is bounded by the negative part of c_U t log p − C_U t(1+log(1/t)), which is O_U(p^(−η_U)) by minimizing this scalar expression. The upper bound evaluates at a minimizer of B on M. This includes the O(1/p) quadrature and the zero target.

Layer-cake integration of A_c gives Parmenides's cut coefficient: A(a)=∫δ({u:a_u>t})dt and 1=∫Σ_(u:a_u>t)1/u dt. In particular, if T is the unique minimizing nonempty cut, M is the single point a_u=h 1_(u∈T), h=1/(Σ_(u∈T)1/u). The constant becomes
```
h Σ_(c: some u∈T divides c) κ_c
 + (h/L) Σ_(c: no u∈T divides c) log((j_c+1)/j_c),
j_c=min_(u∈T) j_u(c,1).
```
On a covered residue, no wrapped term beats h/x. On an uncovered residue, the smallest positive j gives the whole integral. For U={2,3} the unique cut is U and α=4/5. By inclusion–exclusion the harmonic covered constant is (2/3)γ−(1/3)log 2−(1/6)log 3. The uncovered classes 1 and 5 mod 6 each have j_c=1, so their correction adds (1/3)log 2 before multiplying by h=6/5. Thus β*({2,3})−(4/5)log p tends to (4/5)γ−(1/5)log 3 = 0.242050074… for both prime residue classes. An independent dual breakpoint scan obtained 0.24205607 at p=100003, 0.24205807 at p=100019, and 0.24205067 at p=1000003.

```javascript
const probe=p=>{const inv2=(p+1)/2,inv3=(p%3===1?(2*p+1)/3:(p+1)/3);let L=[];for(let z=1;z<p;z++){let a=z*inv2%p,b=z*inv3%p;L.push([a/(a+b),1/a,1/b]);}let d=-L.reduce((a,x)=>a+x[2],0),k;L.sort((x,y)=>x[0]-y[0]);for(const [q,A,B] of L){d+=A+B;if(d>=-1e-12){k=q;break;}}let v=1/p+L.reduce((a,[,A,B])=>a+Math.max(k*A,(1-k)*B),0);return [p,k,v-.8*Math.log(p)];};
for(const p of [101,1009,10007,100003,100019,1000003])console.log(probe(p));
```
