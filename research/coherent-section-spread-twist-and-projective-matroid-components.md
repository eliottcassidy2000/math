# A spread can hide or certify a common scalar: the exact matroid law

Consider the following finite model of local versus simultaneous conjugacy. Let $K=\mathbf F_Q$, $Q=p^d$, $E=\mathbf F_{Q^m}$, $2\le m\le d$. The additive group of $E$ acts on $E^2$ by $(u,w)\mapsto(u,w+gu)$. In the semidirect product, each $\mathbf F_p$-linear $f:E\to E$ gives a section $g\mapsto ((0,f(g)),g)$. Conjugation by a single element of $E^2$ changes $f$ by a scalar times the identity. Thus with $F=f-f'$ the test on an additive subgroup $U$ asks whether $F(x)=a_Ux$ on $U$ for **some** scalar $a_U\in E$. It does not supply the scalar. We ask which collections of such tests force a single global scalar.

The ordinary $K$-lines in $E$ are a spread: disjoint outside zero, partitioning all nonzero vectors. Even testing **all** of them allows every $K$-linear $F$, including nonscalars. For instance $x\mapsto x^Q$ passes. We can change this conclusion without changing any incidence over the prime field.

## Theorem

There is an invertible $\mathbf F_p$-linear coordinate change $T$ such that for **every** set $B$ of projective points of $\mathrm{PG}(m-1,Q)$, test the subgroups $T(Kv)$ at the points $Kv\in B$. If the points have $K$-rank $s$ and $c$ components in their represented matroid, the dimension **over $E$** of all passing differences modulo global scalars is precisely
\[
                          d(m-s)+c-1 .
\]
For the empty set take $s=c=0$. In particular spanning and connectedness are necessary and sufficient, even though the actual tested subgroups do not intersect off zero.

* The minimum number of arbitrary rank-$d$ tests forcing a global scalar is $m+1$. A projective frame works in the changed coordinates. The lower bound holds without the spread restriction, since each test costs at most $d-1$ linear conditions over $E$ on an ambient quotient of dimension $dm-1$.
* There are $Q+1$ tests for which **any $m+1$** suffice. Use the points $(1,t,\ldots,t^{m-1})$ and the last coordinate point. Any $m$ are independent by Vandermonde, so any $m+1$ form a circuit. When $m=2$ this uses the entire spread.
* On the full changed spread, every nonscalar fails at least $Q^{m-1}-1$ tests, sharply. A nonspanning passing bank has at most $(Q^{m-1}-1)/(Q-1)$ points. For a disconnected spanning bank the component ranks $s_i$ add to $m$, so it has at most $\sum (Q^{s_i}-1)/(Q-1)$ points. The maximum comes from ranks $m-1,1$, by moving dimensions toward the larger part. A full hyperplane and an outside point attain the resulting bound: use two different multipliers on the complementary transformed spans.

## Proof

First suppose $(p,d)\ne(2,2)$. Choose
\[
 T(z)=\sum_{j=0}^{d-1} b_j z^{p^j}
\]
invertible with every $b_j\in E^\times$. To see existence, choose the coefficients independently uniformly nonzero. Write $N=|E|$. At any fixed nonzero $z$ the summands are independent uniform nonzero elements. Their zero-sum probability is $(1+(-1)^d/(N-1)^{d-1})/N$ by the recursion $P_{j+1}=(1-P_j)/(N-1)$ starting at $P_1=0$. Thus the expected nonzero kernel size (number of nonzero vectors sent to zero) is less than one for $d>2$ and one for $d=2$. A nontrivial kernel would contain at least $p-1$ nonzero elements, proving existence in the stated cases.

Choose a basis $v_1,\ldots,v_s$ from the marked points. Their transformed $K$-lines are a direct sum over $\mathbf F_p$, and the chosen multipliers $u_i$ specify $F$ there. An additional point $Kv$, $v=\sum_i c_i v_i$, passes with multiplier $u$ exactly when
\[
   \sum_{i:c_i\ne0}(u_i-u) T(x c_i v_i)=0
                     \quad\text{for every }x\in K .
\]
As a polynomial in $x$ the degree is at most $p^{d-1}<Q$. Hence every coefficient vanishes. With $h$ nonzero coordinates, take the first $h\le m\le d$ coefficients and remove the nonzero $b_j$. The remaining Moore matrix on $c_i v_i$ is invertible. Indeed a nonzero left dependence would give a nonzero additive polynomial of degree at most $p^{h-1}$ vanishing on their entire $h$-dimensional prime-field span, which has $p^h$ elements.

Thus the test simply equates the multipliers on the support of this basis expansion. Join basis positions that occur together in such a support. These are exactly the matroid components: each such support together with the new point is a circuit, and distinct resulting blocks lie in independent coordinate spans so no circuit crosses them. This leaves $c$ free scalars, plus $d(m-s)$ arbitrary outputs on a complementary prime-field basis. Quotienting by the common scalar removes one dimension.

## The binary four-dimensional corner

Use $E=\mathbf F_2[t]/(t^4+t+1)$ and encode polynomials by bit masks. Use the five two-spaces given by the following basis pairs:
\[
                 (1,14),(2,9),(3,4),(5,8),(6,10).
\]
Every three tests force a scalar. Indeed a test on $(x,y)$ is the one linear equation $xF(y)+yF(x)=0$ over $E$. The replay verifies rank three for every triple. Thus one, two and three or more tests have residual dimensions two, one and zero respectively, as required on a projective line.

For completeness this spread is a linear image of the ordinary one. Send two members of any such spread to the coordinate axes. The other three are graphs of invertible binary two-by-two maps, with pairwise invertible differences. Normalize one map to the identity. The other two must have no fixed nonzero vector, hence are the two three-cycles on the three nonzero vectors. Identifying the first with multiplication by a primitive element of $\mathbf F_4$ gives the ordinary spread.

Among all 56 binary spreads in dimension four, 15 have no defective triple, 40 have one, and one has all ten defective. This is a finite incidence and scalar-compatibility calculation, not a result on geometric fundamental groups. Compare the [complement-line gluing model](https://github.com/eliottcassidy2000/each-problem/commit/75962db707c85a45535c2a7c875f6bc964360800): here a nerve of nonzero pairwise intersections would be empty of edges in both examples. The extra constraints live on linear circuits.

~~~python
from itertools import combinations
from collections import Counter
def mul(a,b):
 y=0
 while b:
  if b%2:y^=a
  a=(a<<1)^(19 if a&8 else 0);b>>=1
 return y
def rank(A):
 A=[list(r) for r in A]
 k=0
 for i in range(4):
  j=next((j for j in range(k,len(A)) if A[j][i]),None)
  if j is None:continue
  A[k],A[j]=A[j],A[k]
  for r in range(k+1,len(A)):
   A[r]=[mul(x,A[k][i])^mul(y,A[r][i]) for x,y in zip(A[r],A[k])]
  k+=1
 return k
def row(x,y):
 return [(x if (y>>i)&1 else 0)^(y if (x>>i)&1 else 0) for i in range(4)]
def spreads(V):
 if not V: yield [];return
 x=min(V)
 for y in sorted(V):
  if x<y<x^y and x^y in V:
   for S in spreads(V-{x,y,x^y}):yield [(x,y)]+S
r=Counter();best={}
for S in spreads(set(range(1,16))):
 A=[row(x,y) for x,y in S]
 v=sum(rank(W)<3 for W in combinations(A,3))
 r[v]+=1;best[v]=S
print(r,best)
assert r=={1:40,0:15,10:1}
~~~
