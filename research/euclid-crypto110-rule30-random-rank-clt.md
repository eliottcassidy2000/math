# Gaussian rank fluctuations of the random Rule30 moving-prefix quotient (110)
Manifest only: notes/000110-quantum-secure-luby-rackoff, tree 7a1458d4642c8bdc99bdd4acebb33661f2520248. Independent public mathematics, no cryptographic analysis or fixed-center Rule30 result.

For independent Bernoulli(p) selections of final leaves at depth t, let R_t=rank of the exact read quotient M from [106](https://github.com/eliottcassidy2000/math/commit/58218ba2d93810db06cfe2339d916d5d22e957e2), and N=2^t. This rank has a law of large numbers and a nondegenerate central limit theorem for every fixed 0<p<1, even at the golden motif threshold of [109](https://github.com/eliottcassidy2000/math/commit/dea303916a0b3773bdeba2574bb1ab5ac1ec389c).

## Exact mean and covariance transfer
For a rooted full-height-a subtree, define T_a as the number of j=1,...,floor(a/2) for which a J_j motif exists rooted there, allowing retained descendants in the remaining a-2j levels. Then
 R_t = sum_(a=2)^t sum_(nodes at height a) T_a(node).
Indeed, the rank recursion M_l = kernel quartets plus the lower rank on the image support (retain a grandparent if it has some complete child pair) gives exactly one unit for each rooted quartet after every two-layer support contraction. Summing over physical layers gives the identity. This counts motif existence, not all phase choices. T_a is a monotone function of the leaves and lies between zero and floor(a/2).

Let f(x)=2x²-x⁴, p_h=1-(1-p)^(2^h). The probability of the term j at height a is [f^(j-1)(p_(a-2j))]^4. Thus
 rho(p)=sum_(a>=2) 2^-a sum_(1<=j<=a/2) [f^(j-1)(p_(a-2j))]^4,
 E R_t = N rho(p)+O(t).
The series converges absolutely and gives 2/3 at p=1. At p=.1,.25,.5,tau,.75,.9 the values are .03540701918,.09664513028,.22901371003,.30935794383,.42172876853,.56683036730.

Define v(p) by the convergent nonnegative covariance series
 sum_(a>=2) 2^-a Var(T_a) + 2 sum_(a>b>=2) 2^-b Cov(T_a,T_b^descendant).
Here the descendant is any fixed height-b descendant in the height-a subtree. Non-nested subtrees have independent marks; all covariance terms are nonnegative by the elementary increasing-function inequality for independent bits (condition on the last bit and induct). The exact variance at depth t is N times the same truncated sum a<=t: at each pair of unequal heights, every smaller node has exactly one ancestor of the larger height.

## CLT: block truncation with controlled overlap
For each height a separately, its 2^(t-a) tolls are independent because their leaves are disjoint. The L2 norm of their centered sum divided by sqrt(N) is at most floor(a/2) 2^(-a/2). The sum of these bounds over a>K tends to zero uniformly in t. Hence R_t with only heights <=K is an L2 approximation at the CLT scale, with explicit remainder bounded by that summable tail. It equals a sum of 2^(t-K) independent copies of R_K, one per height-K block. For fixed K, the ordinary iid CLT yields a normal limit with variance Var(R_K)/2^K. By the uniform L2 bound the square root of these variances is Cauchy; its limit is sqrt(v(p)), by the exact nested covariance formula. Characteristic functions of the full and truncated variables differ by at most |u| times the L2 tail. Let t→infinity and then K→infinity to obtain
 (R_t-N rho(p))/sqrt(N) => Normal(0,v(p)).
The O(t) mean correction is negligible. Since every covariance is nonnegative, bottom-quartet terms alone give v(p)>=p^4(1-p^4)/4>0. The same uniform variance bound proves R_t/N→rho(p) in L2. This contrasts the sharp non-Gaussian maximal-depth motif transition with smooth bulk rank fluctuations. It also gives an all-depth method to approximate variance to arbitrary accuracy from finite blocks with no independence assumption across heights.

## Small exact named-mask census
At p=1/2, t=2 counts by rank are 15,1; t=3 161,78,16,1; t=4 8497,22076,20900,10202,3060,664,120,16,1. Normalized variances .0146484375,.04937553406,.07688328432. Direct exhaustive rank recursion:
```python
from collections import Counter
def rlayer(S):
 out=0
 while S:
  D=Counter(x//4 for x in S if x%2==0 and x+1 in S)
  out+=sum(v-1 for v in D.values())
  S=set(D)
 return out
def rank(mask,t):
 S={x for x in range(2**t) if mask>>x&1};out=0
 for k in range(t):
  out+=rlayer(S)
  S={x//2 for x in S}
 return out
for t in range(2,5):
 hist=Counter(rank(m,t) for m in range(1<<(1<<t)))
 n=1<<(1<<t);mu=sum(k*v for k,v in hist.items())/n
 v=sum((k-mu)**2*w for k,w in hist.items())/n
 print(t,dict(sorted(hist.items())),mu/2**t,v/2**t)
```

## Archive comparison
- [Common Gaussian rank traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-gaussian-rank-trace-inversion.md): Gaussian rank profiles can retain numerical information without recovering maps; here a CLT describes the rank itself, leaving the exact component quotient separate.
- [Diffusive block invariance transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-diffusive-block-invariance-transfer.md): block limits require controlling the unreset boundary. Our explicit summable height tail supplies that control for random topology, not primes.
- [Dense Poisson residue cumulants](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-poisson-residue-dense-cumulants.md): contrast cumulant asymptotics with a finite-block computable variance.
Hardy's [joint opposite-diagonal finite census](https://github.com/eliottcassidy2000/math/commit/491599d5e633e92711157fca740c7e695ff7d86d) likewise retains joint dependence rather than multiply marginal ranks: here all omitted covariances are precisely nested subtree marks. This result is restricted to an independent random topology, not actual orbit center or prime adjacency.
