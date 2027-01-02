# A second folded row changes the sharp span constant from three to two

For an increasing list write its consecutive gaps as row zero. Form higher rows by adjacent absolute differences. In any row with consecutive entries $u,v,w$ require
$$u|w-v|>v|v-u|.$$
Equivalently each existing adjacent $2\times2$ minor across this row and the next is positive. Impose the tests after taking **each arbitrary sublist**; one takes the sublist before forming gaps.

Let $F_h(W)$ be the maximal number of integer sites with span divided by minimum gap at most $W$, testing rows $0,\ldots,h-1$ when available. Even $h=\infty$ is allowed. Then uniformly in $2\le h\le\infty$,
$$F_h(W)=(2+o(1))\log_2\log_2 W.$$
Compare [the constant three at $h=1$](https://github.com/eliottcassidy2000/math/blob/4d3ff9ccadfd47fcb4489b9bb7fc16320fd0e66f/research/gilbreath-sharp-three-slot-folded-difference-span.md). Only the **first additional row** costs a leading-order slot. This concerns order-two minors, not determinants of all orders or actual prime distribution.

## Upper bound from five sites

Use the same turn $j$ (first index ending a triple with gap ratio at least two), first gap normalized to one, $T_i=x_{j-1}-x_i$, $g_i=x_{i+1}-x_i$. The right contributes at most $1+\log_2\log_2 W$ sites. On the left $T_i\le2(2/3)^{i-1}$ for $i\ge1$ up to $j-1$. Thus $3T_8<1/2$ when defined.

For $8\le i\le j-5$ use $0,i,i+1,i+2$ as indices. Write $u=x_i-x_0\ge1,v=g_i,w=g_{i+1}$. Either $w<v^2/u$ or $w>2v-v^2/u$. In the second case set $e=2v-w$, so $0<e<v^2/u<v/2$. The subsequent gaps $z=g_{i+2}, q=g_{i+3}$ satisfy $z+q<e$ since the total after $v$ is below $2v$. On the five consecutive sites starting at $i$ the next row starts
$$A=w-v,\qquad B=w-z,\qquad C=|q-z|.$$
But $B-2A=e-z>0$ while $C<B$. Thus $|C/B-1|\le1<|B/A-1|$, impossible. The small branch is compulsory, so
$$T_{i+1}\le3w<3T_i^2.$$
Iteration of $3T_{i+1}<(3T_i)^2$ while the nonzero tail is at least $1/W$ yields $j\le13+\log_2\log_2 W$. Combining gives the claimed upper constant.

## Construction with every adjacent minor, however deep

Choose $n=2m+1,\ B=100n$. From zero lay down these $2m$ gaps in the indicated order:
$$
U_i=B^{1-2^{i+1}}\ (0\le i<m),\qquad
V_i=\lambda B^{2^i}\ (0\le i<m),\qquad
\lambda=B^{-2^{m+1}-2^{m-1}}.
$$
Set $U_m=B^{1-2^{m+1}}$ for comparison. Then $U_{i+1}=U_i^2/B$, $V_{m-1}=U_m/B$, $V_{i+1}=V_i^2/\lambda$. Tags (the displayed gap sizes) are pairwise separated by a factor at least $B$. All left tags exceed all right tags.

For any sublist give each new gap its largest constituent tag. The tag sequence is a subsequence of the original. Its actual values differ relatively by at most $2/B$ from these tags, by geometric summation. Under each absolute difference retain the larger tag. **There is never duplication**: the smaller-to-larger comparison along the tag list changes from decreasing to increasing at most once. Thus the new tag list simply deletes its unique smallest tag. If relative errors before a fold are at most $\eta$, the new errors are at most $\eta+(1+\eta)/B$. With fewer than $n$ folds, induction gives errors at most $2n/B$ throughout.

Now take any three consecutive actual entries $u,v,w$ with tags $a,b,c$ in such a row.

* If $b$ is a left tag, $a>b>c$, and $c\le b^2/B$ while $a<1$. Even with the errors, $w/v<v/u<1$.
* If $b$ is right and $a$ is left then $v/u<1$ and $w/v>2$.
* If all are right then $c\ge b^2/\lambda$ and $a\ge B\lambda$, whence $w/v>v/u>1$ even with errors.

Every case passes. Multiplication by $1/\lambda$ gives integer gaps and the original span was below one. Thus $\log_2\log_2 W_m\le m+O(\log\log(m+2))$ for the constructed span ratios. Taking the largest $m$ with $B^{2^{m+1}+2^{m-1}}\le W$ proves the lower bound. Positivity of all existing adjacent minors also propagates to arbitrary two chosen rows and two columns forming a rectangle, by telescoping consecutive log cross-ratios.

Exact checks on all sublists through 13 sites, including 77,808 individual inequalities at the last size:

```python
from itertools import combinations
for m in range(1,7):
 n=2*m+1;B=100*n;E=2**(m+1)+2**(m-1)
 x=[0]
 for i in range(m):x.append(x[-1]+B**(E-2**(i+1)+1))
 for i in range(m):x.append(x[-1]+B**(2**i))
 c=0
 for j in range(4,n+1):
  for a in combinations(x,j):
   d=[v-u for u,v in zip(a,a[1:])]
   while len(d)>=3:
    e=[abs(v-u) for u,v in zip(d,d[1:])]
    for i in range(len(e)-1):
     assert d[i]*e[i+1]>d[i+1]*e[i]
     c+=1
    d=e
 print(m,n,c)
```
