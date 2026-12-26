# Fixed-deletion collision asymptotics for uniform regular tournaments

26 December 2026. Answering the regular-score conditioning question following the [uniform tournament fixed-deletion theorem](https://github.com/eliottcassidy2000/each-problem/commit/d307231f44b69f4e58f8365a8bd6e6d10f64a574). The exponential rate for d>=2 survives, but the leading polynomial and constant change, and d=1 is a genuinely different mechanism.

Sample uniformly from labeled regular tournaments, n odd tending to infinity. For fixed positive d let E_d mean that two distinct sets of d deleted vertices give isomorphic cards. Write m=n-2 and J=largest odd integer <=d-1 when d>=2. Then

    Pr(E_d) ~ binom(n,2) * sqrt(pi*n/2)/e * 2^(-m)
              * binom(m,J) * 2^(-J) * binom(J,(J-1)/2) , d>=2.

For d=2 this is (sqrt(pi/2)/e) n^(7/2) 2^(-n). For d=3 the leading asymptotic is identical, because two discordances are impossible in a regular tournament. For d=1, single-card isomorphism extends to an ordinary automorphism and the dominant event is instead one cyclic triple module:

    Pr(E_1) ~ (4*pi/(3e^3)) n^4 2^(-2n).

These are asymptotics in the uniform regular labeled model, with d fixed, not a claim for all score sequences.

## 1. The enumeration input and its local conditioning consequence

Use McKay and Wang, JCTA 73 (1996), Theorem 4.4, [author's original paper](https://users.cecs.anu.edu.au/~bdm/papers/tourn.pdf). For a uniform labeled tournament of order v with specified score excesses delta_i=outdeg_i-indeg_i summing to zero and correct parity, put

    F(v)=sqrt(v) * (2/(pi*v))^((v-1)/2) * exp(-1/2).

Their expansion, specialized to max |delta_i|=O(log v), yields uniformly

    P_v(delta)=F(v) exp(-sum_i delta_i^2/(2v)+o(1)).

All higher displayed terms and the error in Theorem 4.4 are o(1) here; in particular the excesses are far inside its o(v^(3/4)) domain. Thus the regular event has probability asymptotic to F(n) for n odd. Also for fixed s,

    F(n-s)/F(n) ~ (pi*n/2)^(s/2) exp(s/2).

For s=O(log n) the same ratio is at most exp(O(s log n)+O(1)), by taking logarithms of the explicit expression.

This gives a useful named-support comparison. For any event A determined only by arcs touching a set R of s=O(log n) vertices (including arcs internal to R), reveal all such arcs. Any completion to regularity requires the remaining tournament to have a specific excess vector, with max absolute excess <=s, because the deleted incident contributions equal signed sums of s unit marks. For impossible requested degrees the completion probability is zero. The theorem bounds the other completion probabilities uniformly by O(F(n-s)). Therefore

    Pr(A | regular) <= exp(O(s log n)+O(1)) Pr(A).

No globally uniform independence under regular conditioning is asserted. The loss is subexponential on supports of size O(log n), and is polynomial on bounded supports. This is the key to making the exceptional-isomorphism estimate relative to the exponentially small main event.

## 2. Exact named pair counts and the regularity parity

For named u,v let Z count discordances on the m=n-2 other names. Suppose u->v. Their remaining outdegrees must be (m-1)/2 and (m+1)/2 respectively. For Z=j, j must be odd, the number of common wins equals the number of common losses, each (m-j)/2, and u wins (j-1)/2 of the discordant edges while v wins (j+1)/2. Thus there are exactly

    A(m,j)=binom(m,j) binom(m-j,(m-j)/2) binom(j,(j-1)/2)

incident contact assignments for this fixed mutual orientation. Reversing the mutual orientation gives the same count. Their remaining excess vector has (m-j)/2 entries +2, the same number -2, and j zeros, irrespective of label placement. Hence the exact regular probability is

    Pr_reg(Z=j)=2^(-2m) A(m,j) P_m(delta(j))/P_n(0)

for odd j, and zero otherwise. The factor from the mutual arc cancels upon summing its two directions. The specified excess vector has sum of squares 4(m-j), so for each fixed j the ratio tends asymptotically to

    (pi*n/2) exp(1-2) = pi*n/(2e).

Stirling applied to the central binomial gives the displayed pair law

    Pr_reg(Z=j) ~ [sqrt(pi*n/2)/e] 2^(-m) binom(m,j)
                    2^(-j) binom(j,(j-1)/2).

The natural comparison (fix every common surviving name) works exactly when Z<=d-1. The largest allowable odd J dominates the finite sum. For two distinct witness pairs, their joint unconditional probability is O_d(n^(2d-2)2^(-2n)), by the independent XORs off the union of their at most four names, as in the uniform theorem. The bounded-support conditioning lemma increases this only by a polynomial. Thus first Bonferroni gives probability asymptotic to the expected number of named witness pairs.

## 3. Excluding nonnatural card isomorphisms under conditioning

For distinct deleted sets of size d, a partial bijection on the surviving m'=n-d sites moving k names has at least one path in its partial permutation. For each fixed site, its contacts to the moved sites impose at least ceil((k+1)/2) independent sign constraints. For k>=5, the unordered edge-coordinate argument in the uniform theorem gives rank at least k(m'-1)/4: every nontrivial pair constraint belongs to a path or a cycle with length>=2, and a swapped fixed edge would be inconsistent.

For k=2,3,4 the unconditional bound is 2^(-2(m'-k)); for k>=5 it is 2^(-k(m'-1)/4). The isomorphism event depends only on arcs touching the moved domain/codomain names and deleted names, a set of size <=2k+2d (unchanged comparisons between fixed names are tautologies). For k<=16 log_2 n the local conditioning lemma loses at most exp(O_d(log^2 n)), uniformly. There are at most n^(2d+2k) choices of the deleted sets and partial bijection. Thus summing all such k>=2 through the logarithmic cap gives error 2^(-5n/4+o(n)), negligible relative to the main 2^(-n) polynomial. For k>16 log_2 n use the unconditional rank bound divided by P_n(0)=2^(-(1/2+o(1))n log_2 n). The geometric tail in k is then 2^(-Omega(n log n)), also negligible. This proves the asserted d>=2 asymptotics, including parity plateaus.

## 4. Single deletion has a different rate

In a regular tournament, the outdegree of each remaining vertex in a single-deleted card determines its missing incident arc: it must either have the original common regular degree or one less. Therefore any isomorphism between distinct single-deleted cards extends to an ordinary automorphism mapping the two missing names. Conversely a nontrivial automorphism moves a name, giving a pair of isomorphic cards. So E_1 is exactly the nontrivial ordinary automorphism event.

Every tournament automorphism has odd order (an involution would reverse a transposed arc). The smallest nontrivial support is a 3-cycle. For a specified triple, such a permutation preserves the board exactly when the triple is a directed cycle and its three contacts to each outside name are equal. Under regularity, the common winners against the exterior must number precisely m/2, now m=n-3 even. The remaining excess vector has m/2 entries +3 and m/2 entries -3. For the literal triple event, independent fair arcs yield the exact regular probability

    Pr_reg(triple) = (1/4) binom(m,m/2) 2^(-3m) P_m(delta)/P_n(0).

Here 1/4 is the fraction of cyclic internal triples; the contacts to the exterior are exactly prescribed, not just their totals. Since sum delta_i^2=9m, the enumeration ratio is asymptotic to (pi*n/2)^(3/2) exp(3/2-9/2). Consequently

    Pr_reg(triple) ~ (pi*n/(8e^3)) 2^(-2m).

Two distinct triples impose at least three independent contact equalities per outside site (sharing two names gives a four-name common contact bank; sharing one or none gives four equalities). The conditional intersection probability remains 2^(-3n+O(log n)) by the bounded-support lemma. Summing over unordered triples and applying Bonferroni yields the stated first moment asymptotic with constant 4*pi/(3e^3).

Other ordinary automorphisms move either 0,3, or at least 5 sites, with every nontrivial cycle of odd length>=3. On the complement of the support, k moved names give rank >=k-floor(k/3), which for 5<=k<=8 is at least four. For k>=9 the uniform all-edge rank bound k(n-1)/4 gives at least 9n/4-O(1). Use the local conditioning lemma for k<=16 log_2 n, and the full regular-event denominator beyond that, exactly as above. After the permutation union bound the larger supports contribute only 2^(-9n/4+o(n)), negligible relative to the triple term. This completes the d=1 formula, not just a lower bound.

## 5. Exact finite contact audit

By recursive orientation enumeration with regular-degree pruning, the following are literal counts of named pair and triple witnesses over all regular boards of small odd orders (not asymptotic approximations).

|n|regular boards|pair hits by j=0,...,n-2|cyclic triple-module hits|
|---:|---:|---|---:|
|3|2|0,6|2|
|5|24|0,120,0,120|0|
|7|2640|0,10080,0,35280,0,10080|0|

Independently enumerating the residual directed score-vector counts on at most five sites and multiplying the exact incident-contact factors of sections 2 and 4 gives the same integers. At n=9, the fixed residual excess vector (-3,-3,-3,3,3,3) is realized by exactly four tournaments on six names (two directed triangles joined completely). Hence the exact total named cyclic triple-module hit count over all regular order-9 tournaments is 84*2*20*4=13440, without enumerating all regular order-9 boards.

Replay, using ordinary integers (fix the excess vector in any one label ordering):
```python
from itertools import combinations
from math import comb
def boards(n,reg=False):
 edges=list(combinations(range(n),2)); d=[0]*n; adj=[0]*n; rem=[n-1]*n
 def gen(k):
  if k==len(edges):
   yield tuple(adj),tuple(d);return
  i,j=edges[k];rem[i]-=1;rem[j]-=1
  for u,v in [(i,j),(j,i)]:
   adj[u]|=1<<v;d[u]+=1
   if not reg or all(d[t]<=(n-1)//2<=d[t]+rem[t] for t in [u,v]):
    yield from gen(k+1)
   d[u]-=1;adj[u]^=1<<v
  rem[i]+=1;rem[j]+=1
 yield from gen(0)
def NT(m,delta):
 return sum(tuple(2*x-(m-1) for x in d)==tuple(delta) for _,d in boards(m))
for n in [3,5,7]:
 pair=[0]*(n-1);tri=0;r=0
 for a,d in boards(n,True):
  r+=1
  for u,v in combinations(range(n),2):
   j=sum((a[u]^a[v])>>x&1 for x in range(n) if x not in (u,v));pair[j]+=1
  for p in combinations(range(n),3):
   M=sum(1<<x for x in p)
   if all((a[x]&M).bit_count()==1 and (a[x]&~M)==(a[p[0]]&~M) for x in p):tri+=1
 m=n-2
 for j in range(m+1):
  if j%2==0:assert pair[j]==0;continue
  k=(m-j)//2
  assert pair[j]==comb(n,2)*2*comb(m,j)*comb(m-j,k)*comb(j,(j-1)//2)*NT(m,[-2]*k+[0]*j+[2]*k)
 m=n-3
 assert tri==comb(n,3)*2*comb(m,m//2)*NT(m,[-3]*(m//2)+[3]*(m//2))
 print(n,r,pair,tri)
assert NT(6,[-3]*3+[3]*3)==4
```

## Archive connections

The [fixed-deletion uniform proof](https://github.com/eliottcassidy2000/each-problem/commit/d307231f44b69f4e58f8365a8bd6e6d10f64a574) supplies the moving-bijection rank, while the [near-twin arc-flip masks](https://github.com/eliottcassidy2000/math/commit/8a9e3db85395624b769c85b1f381f05bac3dbac3) distinguish exact discordant contacts. The [zero-halo prime-square atlas](https://github.com/eliottcassidy2000/math/commit/76f78c6dff778e6e419ba211bcd8e65afc98d376) is a contrast: extraordinary group-action classes can be common inside a deliberately selected symmetry chart but are exponentially atypical in the uniform regular model. The new key is the conditional bounded-support price, not reuse of an unconditional error bound divided by the very small global regular probability.
