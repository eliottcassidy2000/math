# Gaussian typical coset distance for the full Rule30 prefix read code (118)

Manifest only: 000118-secret-sharing-superlinear-shares, tree 200b54f79b71ecc5af2864d87925be4c22ff36ba. Independent public mathematics, not cryptographic analysis or a stationary-center Rule30 claim.

The previous [117](https://github.com/eliottcassidy2000/math/commit/237942e9455e67d2d17a9817c8845550fbde464a) gave an exact weighted coset decoder and full-layer worst radius n/4. For a uniformly random syndrome of a full layer of n=2^k coordinates, what is the typical minimum physical weight L_n of a coset representative? It has a nondegenerate CLT and mean density approximately .1293598448, far below worst n/4.

## Exact recursive law
Normalize each unary min-plus cost as a minimum offset plus a nonnegative excess W for the disfavored bit. A pair XOR has excess min(W1,W2): changing the favored XOR requires flipping at least the cheaper input. In a four-site group put A=min(W1,W2), B=min(W3,W4). The independent fair quartet syndrome either agrees with the favored parity or disagrees. In the agreeing case the next excess is A+B, offset zero. In the disagreeing case excess |A-B|, extra offset min(A,B). The next preferred bit is explicitly obtainable, but for the random-syndrome law it can be absorbed by shifting the remaining independent fair syndrome. Indeed canonical quartet reads across all contracting levels form a triangular basis of M; their uniform syndrome coordinates are independent, and subtracting previous preferred bits is a bijective triangular transformation.

Begin W_0=1. At recursion stage a use four independent W_a copies and a fair independent bit E. Define
 W_(a+1)=A+B if E=0, |A-B| if E=1;
 Z_a=E min(A,B).
Every stage has n/4^(a+1) disjoint blocks, each independently operated at that stage; across stages the offsets and excesses are coupled. The sum of all offsets is exactly L_n, including the last free excess whose minimum is zero. Consequently
 ell = sum_(a>=0) (1/(2*4^(a+1))) E min(W_a^1,W_a^2,W_a^3,W_a^4).
The finite mean truncates this series at floor(k/2)-1. This gives a rational recurrence of finite distributions at every stage.

## Tail and CLT
W_a<=2^a. Let p_a=P(W_a>0). Since at least one pair must have positive minimum, p_(a+1)<=2p_a². Exactly p_1=1/2, p_2=13/32. Therefore p_a decays doubly exponentially after stage 2. The missing mean density tail from stage h is bounded by sum_(a>=h)2^a p_a^4/(2*4^(a+1)), so E L_n=n ell+o(sqrt(n)) as k→infinity.

Center each stage offset sum and divide by sqrt(n). Its L2 norm is at most 2^a p_a²/(2^(a+1))=p_a²/2, since a nonzero offset requires all four positive, and stage blocks are independent. Thus all stages beyond K have summable, uniformly vanishing L2 tail. At fixed K the partial offset sum is a sum of n/4^K iid copies of L_(4^K). Apply the ordinary iid CLT and then K→infinity, using the summable tail to show convergence of centered characteristic functions and square-root variances. This proves
 (L_n-n ell)/sqrt(n) => N(0,v),
 v=lim_K Var(L_(4^K))/4^K.
Positive variance does not follow from assuming cross-scale positive covariance. Instead, in each 16-leaf block the events of four bottom mismatches (probability 1/16) and exactly three (probability 4/16) both yield final excess zero, but total local costs 4 and 3. Given all block excesses and higher independent mismatch bits, later costs are fixed and local costs independent. Thus the conditional variance contribution is at least (1/16)(4/16) per 16-block after unconditional averaging, giving v>=1/1024>0. This is an explicit relative rank metric CLT distinct from the topology-rank CLT of 110.

## Numerical replay
```python
from collections import defaultdict
from fractions import Fraction as Q
D={1:Q(1)};s=Q(0)
for a in range(5):
 A=defaultdict(Q)
 for u,p in D.items():
  for v,q in D.items():A[min(u,v)]+=p*q
 charge=sum(Q(1,2)*min(u,v)*p*q for u,p in A.items() for v,q in A.items())
 s+=charge/Q(4**(a+1))
 E=defaultdict(Q)
 for u,p in A.items():
  for v,q in A.items():
   E[u+v]+=p*q/2;E[abs(u-v)]+=p*q/2
 D=E
 print(a,len(D),float(1-D.get(0,0)),float(charge),float(s))
assert 1-D[0]<Q(49,1000)
```
Partial sums .125,.12890625,.1293318569660,.1293592503990,.1293598434866; the simple p_a bound gives a certified tail under 3e-8. A separate floating point continuation through stage 8 gives .12935984482382812 (numerical, not asserted as a rational identity). The finite n=16 mean .12890625 per coordinate agrees with the exact coset polynomial census.

Roots: [repeated bank Gaussian threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-repeated-bank-gaussian-threshold.md), [Gaussian rank budget trimming](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gaussian-rank-budget-and-quantile-trimming.md), [Erdős25 exact common-face variance](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-exact-intersection-reciprocal-link-variance.md). Heraclitus's stopped score covariance distinguishes independent physical graph realizations from averaged full rank; our offset CLT similarly separates independence within one scale from shared upper/lower increments. This is not a distribution law for actual prime gaps or Rule30 central cells.
