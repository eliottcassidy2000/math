# Every fixed higher split-plant shell has a finite universal limiting mass

The [first-shell logarithmic enhancement](https://github.com/eliottcassidy2000/each-problem/commit/adebf35601f5525303935b643d457a8a7b19960e) and [second-shell calculation](https://github.com/eliottcassidy2000/math/blob/10415b1f6790e5d0e847d72ba3b495e225c733d3/research/lagrange-split-plant-second-shell-20261225.md) extend to an entire fixed-gap ladder.

Let n=L+m with m even, L=m+O(1), L>=m. Compare full Hamilton-path planting h to the positive split plant s consisting of an oriented L-path and oriented m-cycle, uniformly labeled; write f=s-h for their Walsh likelihood difference. Set U_m=2m/(n)_m, the squared mass of the whole-cycle term at degree m. Then for every FIXED integer r>=1,
```
||f_(m+2r)||_2² / U_m  ->  2^(2r-1) / [(2r)(2r)!].
```
The intervening odd-degree shells vanish. Thus the first log-enhanced shell dominates every fixed collection of subsequent shells by a logarithm. The limiting ratios to the pure cycle unit begin 1/2, 1/12, 1/135, 1/2520; the sum of the limiting constants converges. This does not exchange the limit with the unbounded shell sum, which remains the all-shell question.

## 1. Named placements: isolate the finite excess gap

Use the [formal pole representation](https://github.com/eliottcassidy2000/math/blob/1ed8caceaaba60edfad72443ff113ab00c6572d7/research/lagrange-balanced-path-cycle-testing-exponent-20261225.md). For j labeled even runs, with lengths k_i>=2, k=sum k_i=m+2r, introduce squarefree w_i and
```
A(z)=z+sum_i w_i z^(k_i+1), A(ρ)=1,
1-A(z)=(1-z/ρ)U(z),
U(z)=ρ(1+sum_i w_i sum_(a=0)^(k_i) z^a ρ^(k_i-a)).
```
The full path series is 1/(1-A), the circle series is z A'/(1-A). The full n-path coefficient equals the product of pole terms for the split because n>k. Path extraction at length L differs from its pole only in z-powers>L from 1/U, with correction
```
δ_path= -sum_(a>L) [z^a](1/U) ρ^(a-L).
```
Circle extraction differs by δ_circ=-m[z^m]log U. Every marker subset I has polynomial z-degree at most k_I=sum_(i in I)k_i in the non-pole factors. Hence a nonzero correction needs k_I>=m (circle) or k_I>L (path). No product of both corrections can reach the full marker as k=m+2r<L+m for sufficiently large m. The split minus full placement difference Δ is the sum of one-sided corrections multiplied by the other pole, with marker subsets disjoint.

## 2. Circle leading term and uniform fixed-r error

Let I have i named runs and k_I=m+D, 0<=D<=2r. For the full marker on I, the circle log coefficient satisfies
```
[z^m w_I] log U
 = (-1)^(i-1)(i-1)! [ i^D/D! + O_r((1+i)^(D-1)) ]    (D>=1).
```
At D=0 the bracket is exactly 1.

Proof: expand log(1+sum w_i S_i), S_i=sum_(a=0)^ki z^a ρ^(ki-a). With all i markers selected, the factor is (-1)^(i-1)(i-1)! times the number of deficit vectors 0<=d_a<=k_a, sum d_a=D; every ρ factor has constant term 1. This is binom(i+D-1,D)+O_r((1+i)^(D-2)), since all k_a>=2 and an invalid vector has a deficit >=3 at a named position (no such vectors if D<=2). If a term selects only i-b markers, the missing b markers must have total edge length e>=2b and e<=D. The selected deficit is D-e. Their remaining ρ coefficient is bounded solely in terms of r: it is computed by the root equation restricted to missing markers of bounded total edge length and bounded exponent. The selected factorial relative to (i-1)! is O_r((1+i)^(-b)); the number of missing subsets is O_r((1+i)^b). The deficit count is O_r((1+i)^(D-2b)). Summing b>=1 proves the stated error, with no assumptions about the distribution of the k_i. At D=0 no marker is missing.

For all j markers, the dominant circle correction therefore has normalized value
```
Δ/[(-1)^j m(j-1)!] = j^(2r)/(2r)! + O_r((1+j)^(2r-1)) + other-sided/subset corrections.
```
We will show the additional errors vanish in the weighted square sum below.

## 3. Proper subset and path corrections

Choose q>=1 omitted runs on the other shore, with total edge length t<=2r, t>=2q; necessarily q<=r. Let A_short be the number of runs of length <=2r in the full run composition. There are at most A_short^q such subsets. The remaining i=j-q runs satisfy the circle estimate with D=2r-t. Their factorial divided by (j-1)! is O_r((1+j)^(-q)); their deficit count is O_r((1+j)^(2r-t)). The path factor for the omitted q runs is exactly (L-t)_q because L>t, bounded by O_r(m^q). Therefore the total absolute normalized proper-subset circle correction at each q is at most
```
C_r A_short^q m^q (1+j)^(2r-3q).
```
A path correction (on any subset I) requires k_I>L. In the expression for δ_path, each coefficient involves [w_I z^a] of V^(-1) times ρ^(a-L-1), where V=1+sum w_i S_i. Omitting internal markers consumes at least two edge-degree units each as before. The possible selected deficits are <=k_I-L-1<=2r-t-1; their ρ powers are bounded in terms of r. The factorial is now i! rather than (i-1)!, so absolute correction is at most C_r i!(1+i)^(2r-t-1). Multiply by the omitted small circle placement O_r(m^q). Upon normalization by m(j-1)!, the bound is
```
C_r A_short^q m^(q-1) (1+j)^(2r-3q)
```
including q=0 with factor m^(-1). Thus it too is negligible in the same square sum. If a proposed subset has insufficient length to make its correction, simply omit it. All constants depend only on fixed r and bounded L-m.

In the specific r=1,L=m case the exact normalized difference is
```
(m-2)/m * j(j+1)/2 - a_2 (m-2)/(j-1)
```
where a_2 counts two-edge runs; the second term is zero for j=1. Indeed the full log U top-minus-two coefficient counts binom(j+1,2) deficits, the path's two omitted top powers cost j(j+1)/m, and the only proper subset omits a two-edge run. This also checks the preceding general error bookkeeping against the independent second-shell proof.

## 4. Weighted square summation

Let N=k/2=m/2+r. Average over equally weighted ordered positive compositions of N into j parts (half-run lengths). The number of named supports is (n)_(k+j) binom(N-1,j-1)/(2^j j!). Walsh coefficients are the overlap placement differences multiplied by common traversal sign 2^j/(n)_(k+j); odd runs vanish. Therefore forest shell mass divided by U_m equals
```
sum_j S_j E |Δ/(m(j-1)!)|²,
S_j = [m 2^(j-1)(N-1)_(j-1)]/[j (L)_(j+2r)].
```
For large m every j<=N is eligible. By factoring the product in S_j,
```
S_j <= C_r exp(-c j²/m)/(j m^(2r)),
S_j ~ exp(-t²/2)/(j m^(2r)) when j/sqrt(m)->t>0.
```
Indeed compare each ratio (m+2r-2a)/(L-a), a=1,...,j-1. The first O(r) ratios cost bounded factors; the rest have logarithmic decrement at least c a/m, yielding domination. Locally at diffusive j, the sum of their logs is -j²/(2m)+o(1), and the remaining 2r+1 denominator factors give the displayed prefactor.

We must average the number of short runs rather than assume a typical composition. For any fixed positive integer ell<=2r, the count of ordered distinct marked short parts has expectation at most C_r(j²/m)^ell: for each specified part, the probability of a prescribed value <=r is bounded jointly by (C_r j/m)^ell, by deleting the specified parts from a uniform composition (the maximum is attained at all specified values 1). Summing over placements and possible values gives the bound. Therefore
```
E A_short^(2q) <= C_r sum_(ell=1)^(2q) (j²/m)^ell.
```
With the proper-subset bound and S_j above, its total square contribution is bounded by a finite sum of terms
```
m^(2q-2r-ell) sum_(j>=1) exp(-c j²/m)(1+j)^(4r-6q+2ell-1).
```
If the power of j is greater than -1 this is O_r(m^-q) by the diffusive integral. At power -1 it is O_r(m^-q log m); below -1 the sum is bounded and the front power is O_r(m^-1), because q<=r and ell>=1. Hence every proper-subset correction contributes o(1) in squared mass. Path corrections obey the same estimate with an extra m^-2, or for q=0 they contribute O(m^-2). The main circle approximation error is one lower power of j and similarly contributes o(1). Cross terms are o(1) by weighted Cauchy–Schwarz against the bounded main square sum.

The main forest sum is now a dominated diffusive Riemann sum:
```
sum_j S_j j^(4r)/(2r)!²
 -> 1/(2r)!² integral_0^∞ t^(4r-1) exp(-t²/2) dt
 = 2^(2r-1)(2r-1)!/(2r)!².
```
If the support contains the full m-cycle instead of only forests, the remaining 2r edges are a forest in the L-path. There are at most r runs there, and for each composition its squared mass relative to U_m contains (L-2r)_j²/(L)_(2r+j)=O_r(L^(j-2r))=O_r(L^-r). Thus the full-cycle extensions contribute o(1), completing the fixed-shell limit.

## 5. Exact all-shell finite replay (not an all-shell asymptotic)

A partition DP can avoid individual named supports. For a multiset of positive half-run lengths p with multiplicities v_a, j=|p|, k=2 sum p, compute
```
Δ(p)=sum_(S subset of run labels)
 [circle(m,2 sum_(i in S)p_i,|S|) * (L-(k-2 sum_(i in S)p_i))_(j-|S|)]
 -(n-k)_j,
circle(m,u,i)=1 if i=0;
 m*(m-u-1)_(i-1) if u+i<=m and i>0;
 0 otherwise.
```
A falling factorial with positive order and insufficient sites is zero. Accumulate subset count by pair (|S|,sum p_i) via a two-dimensional integer DP. The full mass of that pattern is 2^j Δ²/[(n)_(k+j) prod_a v_a!]. For cycle-containing supports, replace Δ by the path count (L-2r)_j and use numerator 2m*2^j in place of 2^j; denominator is the same. Integer placements and denominators are exact, final ratios below numerically rounded.

For balanced m=4,6,8,10,12,16,20,24,30,40, every shell through n-1 was evaluated. Tail mass after the first shell divided by first-shell mass at m=8,16,24,40 is .2816531, .2436892, .2176205, .1905457. At m=40 the next three shell ratios are .1751753, .0147993, .0005602. These trends support a small total tail, but the fixed-r estimates do not justify an asymptotic for the entire sum.

## Translations and scope

[Physical parity-window local repair](https://github.com/eliottcassidy2000/math/commit/fa43279118b472844e954c7abf146a2328a61b22) uses an actual shared address before projecting to entropy; here the small number of omitted short runs is the physical address error, not an arbitrary entropy correction. [Mixed-line mesoscopic pair law](https://github.com/eliottcassidy2000/math/commit/49e73bc70de12ac5614ae9636cd27becb2acd91d) similarly separates a finite scale integration from the exact atom. The archive's [named double port](https://github.com/eliottcassidy2000/math/commit/121613de1f4f864b4d726973edb47cd23fd8fe4e) provides the ordered pair-stock analogy.

No ordinary Collatz implication or Chan–Pak existence claim. To bound the entire higher-shell sum, the constants and composition tails above must be made uniform as r grows with m.
