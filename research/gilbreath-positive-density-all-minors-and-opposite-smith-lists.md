# Positive density of totally positive prime difference triangles, with two local Smith laws

This strengthens the [two-ended valuation construction](https://github.com/eliottcassidy2000/math/blob/2960743480e8789f576084451279cef4c86e3a2a/research/gilbreath_actual_prime_two_ended_valuation_register_20261214.md) from individual cells to **all minors**. It uses the fixed-size averaging argument of [Maynard, Dense clusters of primes in subsets, proof of Theorem 3.3, (6.20)–(6.26)](https://arxiv.org/pdf/1405.2593#page=10), not a prime-tuples conjecture. For the distinction between ordinary monotonicity and signs on minors, compare [the monotone prime runs in shared carry chambers](https://github.com/eliottcassidy2000/math/blob/2960743480e8789f576084451279cef4c86e3a2a/research/gilbreath-primes-in-carry-chambers.md).

Fix $m\ge 1$, a positive integer $M$, and distinct primes $p,q$ (either may be 2). Among **actual consecutive** prime runs $P_0,\ldots,P_m$ in $[X,2X]$, at least $c X/\log X$ satisfy the following simultaneously, for all sufficiently large $X$. Constants can depend on all fixed data. Set
\[
 g_i=(P_{i+1}-P_i)/2,\qquad G_{t,i}=(D^tg)_i,\quad
 (Dg)_i=|g_{i+1}-g_i|,\qquad t+i<m.
\]

* Every cell is divisible by $M$. Each row is strictly increasing wherever comparisons exist, and $G$ is strictly totally positive on its triangular domain: every fully present minor with rows and columns in increasing order has **positive** determinant. Each size-$r$ such determinant is comparable to $(\log X)^r$.
* Put $A_i=v_p(g_i)$ and $B_i=v_q(g_i)$. Both sequences are strictly convex, the former increasing and the latter decreasing. For rows $t_0<\cdots<t_{r-1}$ and columns $i_0<\cdots<i_{r-1}$ with $t_{r-1}+i_{r-1}<m$, write $Z=\det G[t,i]$. Then
\[
\begin{split}
 v_p(Z)&=v_p\left(\frac{\prod_{a<b}(t_b-t_a)}{\prod_{a=0}^{r-1}a!}\right)
       +\sum_{a=0}^{r-1} A_{i_a+r-1-a},\\
 v_q(Z)&=\sum_{a=0}^{r-1} B_{i_a+t_{r-1-a}} .
\end{split}
\]
These have different mechanisms. The $p$-leading terms in the entries have rank one after scaling out the column powers, so skipping rows can cost an extra Vandermonde factor. For $q$ the opposite diagonal of the displayed matrix already has uniquely smallest valuation.
* For the top-left $h\times w$ rectangle, $h+w\le m+1$, the valuations of its $r$th determinantal divisor (gcd of the size-$r$ minors) are
\[
                 r A_{r-1},\qquad r B_{h+w-r-1}
\]
at $p,q$ respectively, for $1\le r\le\min(h,w)$. Successive differences give the two local Smith lists.

This is a theorem about **translated** triangles, not the exceptional left wall rooted at the prime 2. The size is fixed before $X$ tends to infinity.

## 1. A positive proportion with independently spaced real and local coordinates

Here is the precise use of Maynard's averaging step. In his notation take the progression $2n+1$ (progression modulus 2 is unrelated to our $q$), require at least $m+1$ primes and take his fixed sufficiently large $k$, with sufficiently small fixed $\eta$. We may require the $k$ shifts $b_j$ in the forms $2n+1+2b_j$ to satisfy
\[
 b_j/\log x\in I_j,\qquad b_j\equiv a_j\pmod W,
\]
for fixed ordered, disjoint open intervals of positive length inside $(0,\eta/4)$ and a fixed modulus, provided every such tuple is admissible.

Indeed, restrict (6.20) to these tuples. The estimates through (6.22) apply to each admissible tuple before summation: the same lower bound $\gg_k x(\log x)^k$ per tuple uses the uniform singular-series lower bound, and the exclusion of all other rough offsets is charged over the same full ambient interval, not just the boxes. There are $\gg_{k,I,W}(\log x)^k$ such tuples by elementary progression counting. A positive summand is $O_k((\log x)^{2k})$ and determines its tuple uniquely from $n$: the tuple consists of all offsets in the interval with no screened small prime factor. In particular **no other prime** lies between its prime members. Thus $\gg x$ different $n$ contribute. Set $x=\lceil X/2\rceil$, discarding $O(\log X)$ end positions to stay inside $[X,2X]$. The first prime in the first $m+1$ selected primes allows only $O(\log X)$ possible base positions, giving the asserted number of runs. This use of the proof rather than the bare theorem matters: the selected sublist is uncontrolled.

Use indices $j=0,\ldots,k-1$. Choose the congruences so that each $b_j$ is divisible by $M$ and by all primes through $k$, with
\[
 v_p(b_j)=D_0\,3^j,\qquad v_q(b_j)=D_0\,3^{k-1-j}.
\]
Here $D_0$ is larger than $v_p(M),v_q(M),1$ and all the finitely many $p$-valuations of the Vandermonde quotients in the statement. These congruences are compatible by the Chinese remainder theorem. Admissibility holds because small primes see just the common form $2n+1$, while primes above $k$ see fewer forbidden residues than their size.

If the chosen sublist is $j_0<\cdots<j_m$ then $g_i=b_{j_{i+1}}-b_{j_i}$ and
\[
 A_i=D_0\,3^{j_i},\qquad B_i=D_0\,3^{k-1-j_{i+1}}.
\]
Each is strictly convex even after arbitrary deletions, by the factor of at least three between successive terms in its increasing direction.

## 2. Real order of every minor

Take the real boxes close to $\delta R^{3^j}$, with $R$ large and then $\delta$ small enough to fit the allowed range. First work at the centers and suppress the common factor $\delta$. Each ordinary difference $\Delta^t g_i$ has leading term $R^{3^{j_{i+t+1}}}$ with coefficient one. All available ordinary differences are therefore positive for large $R$, so they agree with the absolute differences. In a determinant the **main diagonal** uniquely maximizes the sum of the leading exponents: for a strictly convex list $u$, swapping an inversion increases the sum of $u_{t_a+i_{\pi(a)}}$. Apply this to $u_s=3^{j_{s+1}}$. Hence the leading coefficient is positive. There are finitely many sublists and minors. Choose one $R$ working for all, rescale and shrink to small boxes whose closures preserve all strict inequalities. Homogeneity gives the claimed logarithmic sizes.

## 3. Local orders and cancellation

At $q$, expansion of the ordinary difference gives $v_q(G_{t,i})=B_{i+t}$ from its last term. Strict convexity now **minimizes** the valuation sum on the reverse permutation, proving the second formula without cancellation.

At $p$, factor the minor through the shift index $s$ using
\[
 G_{t,i}=\sum_{s=0}^{t_{\max}}(-1)^{t-s}\binom ts g_{i+s}.
\]
In Cauchy–Binet, for any chosen $s_0<\cdots<s_{r-1}$ the second determinant has valuation $\sum_a A_{i_a+s_{r-1-a}}$, again by strict convexity and a unique reverse minimum. This is least for $s=0,\ldots,r-1$, and for every other set it rises by at least $D_0$ since the $A_i$ are strictly increasing multiples of $D_0$. For the least set the first determinant is, up to sign, precisely the Vandermonde quotient: the binomial polynomials have leading coefficients $1/s!$. Its valuation is less than $D_0$. The other first determinants are integers and cannot catch up. This proves the first formula, including its correction. For example skipping from row 0 to row 2 in a two-row minor adds one at $p=2$.

For the rectangular gcd, choose the first $r$ columns and consecutive rows at $p$, and the last $r$ rows and columns at $q$. The formulas show separately that these attain the minimum possible valuations. They need not be the same minor.

## 4. Independent arithmetic replay

The following **synthetic test** uses eight gaps, not a prime search. The local exponents have minimum spacing 8, sufficient for this finite test. All 255 fully present minors agree, including 66 with a nonzero binary Vandermonde correction. The prime existence argument is §1, not this test.

~~~python
from itertools import combinations as choose, permutations
from math import prod, comb, factorial
def det(A):
 return sum((-1)**sum(x>y for x,y in choose(P,2))*prod(row[j] for row,j in zip(A,P)) for P in permutations(range(len(A))))
def v(u,p):
 assert u
 if p==2:return (u&-u).bit_length()-1
 lo,hi=0,1
 while u%p**hi==0:hi*=2
 while hi-lo>1:
  t=(lo+hi)//2
  if u%p**t:hi=t
  else:lo=t
 return lo
m=8
A=[4*3**i for i in range(m)]
B=A[::-1]
# create small unit-lifted integers within factor 2 of prescribed real sizes
g=[]
for i in range(m):
 M=2**A[i]*3**B[i]
 q=2**(15000+10*i*i+20*i)//M
 g.append(M*(q+1-q%6))
G=[g]
for i in range(m-1):
 G.append([b-a for a,b in zip(G[-1],G[-1][1:])])
N=0;E=0
for r in range(1,m+1):
 for t in choose(range(m),r):
  V=prod(y-x for x,y in choose(t,2))//prod(map(factorial,range(r)))
  for I in choose(range(m-t[-1]),r):
   z=det([[G[d][i] for i in I] for d in t])
   assert z>0
   assert v(z,2)==v(V,2)+sum(A[i+r-1-j] for j,i in enumerate(I))
   assert v(z,3)==sum(B[i+t[r-1-j]] for j,i in enumerate(I))
   N+=1;E+=V%2==0
print(N,E)
~~~
