# Full strict total positivity after every deletion has the same sharp leading constant

For a finite increasing integer list, take any sublist, take its gaps, and stack the successive rows of adjacent absolute differences, left justified. Require **every square minor fully present** in every such triangle to be positive. Write $W$ for the span bound in units of the shortest original gap. Then the maximum possible number of sites is
$$
 (2+o(1))\log_2\log_2 W.
$$
The upper bound only needs [two levels of adjacent order-two tests](https://github.com/eliottcassidy2000/math/blob/970f3e4081b06be71925814a95da4f9d1d22a36d/research/gilbreath-sharp-two-slot-all-depth-folded-gap-minors.md). The [one-level constant is three](https://github.com/eliottcassidy2000/math/blob/4d3ff9ccadfd47fcb4489b9bb7fc16320fd0e66f/research/gilbreath-sharp-three-slot-folded-difference-span.md). This note proves the matching lower bound even at arbitrary minor order. Dominance of the main diagonal is *not* required: on a falling segment its leading terms cancel.

## Two scales

Let $n=2m+1$, $B=2^{10n^2}$ and $E=(n+1)2^{m+1}+2^{m-1}$. Use $2m$ consecutive gaps
$$
 B^{1-2^{i+1}}\quad(0\le i<m),\qquad B^{-E+2^i}\quad(0\le i<m),
$$
in this order. One may multiply each gap independently by any real scalar in $[1,2]$. With unit scalars, multiplication by $B^E$ gives integers. The unscaled span is below one, so the span ratio is below $B^E$. Consequently $\log_2\log_2(B^E)=m+O(\log m)$; choose maximal $m$ with $B^E\le W$.

Fix a sublist. Its raw gaps are sums of disjoint consecutive blocks. Give each its largest power as tag, keeping that power's scalar. The tags form a subsequence of the two original lists. Let $l$ be the number tagged left. They decrease until the transition to the right tags, which are all smaller than any left tag and increase thereafter. Every two different powers are separated by a factor at least $B$.

An absolute difference retains the larger of its two tags. Indeed each original block sum differs from its leading term by at most $2/(B-1)$ times the tag. If the current error in these units is $\eta$, the next is at most $\eta+(2+\eta)/B$, below $1/4$ throughout the fewer than $n$ folds. The larger tag therefore fixes the sign. Each fold deletes precisely the smallest remaining tag: the same tag cannot win both adjacent comparisons. Thus for a present cell in row $r$, column $j$ (both zero based), the leading tag is the raw one at $j$ if $j<l$, and at $j+r$ otherwise. To see this directly the cell retains the largest tag in the whole interval $[j,j+r]$. Signs are now fixed: subtract the next column from the current at a left index, the current from the next at a right index.

Treat all entries as Laurent polynomials in $B$ with these fixed signs. We will show the leading coefficient of each minor is positive and at least one. The sum of absolute coefficients of an entry is at most $2n\,2^n$ by repeated differencing; that of a minor is at most $n!(2n\,2^n)^n<B$. Thus even after all cancellations the chosen numerical $B$ suffices.

## Falling columns: an anti-diagonal and a Pascal determinant

First erase every original right monomial from the polynomials, **without** changing the chosen signs. Let $g_j$ be the remaining raw gaps, zero for $j\ge l$. For a left column the remaining cell equals
$$
 \sum_{s\ge0}(-1)^s\binom{r}{s}g_{j+s}.
$$
This follows by induction since the right portion is zero. Consider $h$ selected left columns $j_1<\dots<j_h$ and $h$ increasing rows $r_1,\ldots,r_h$. Cauchy–Binet expands the determinant over $s_1<\dots<s_h$ with factors
$$
 \det[\binom{r_i}{s_k}]\;(-1)^{\sum s_k}\;\det[g_{j_b+s_k}]_{k,b}.
$$
The leading degrees $d_j=\deg g_j$ on $j<l$ are strictly decreasing and strictly concave: they are a subsequence of $1-2^{i+1}$, where each later drop dominates the sum of all earlier drops. For fixed shifts, a nonzero product of greatest degree must pair larger shifts with smaller columns. Indeed if $s<s'$ and $j<j'$ occur in the same order, swapping keeps indices below $l$ and strictly increases $d_{j+s}+d_{j'+s'}$ by concavity. This proves unique anti-diagonal dominance if any product exists.

The highest such degree across all shifts uses $s_k=k-1$: the anti-diagonal then has $j_b+h-b\le j_h<l$, and increasing any shift strictly loses degree. Its permutation sign $(-1)^{h(h-1)/2}$ cancels the sign of the shifts. The remaining Pascal determinant is
$$
 \prod_{i<k}(r_k-r_i)/\prod_{i=0}^{h-1}i!,
$$
a positive integer by polynomial Vandermonde. Hence the leading coefficient is at least one, and the leading degree does not depend on which increasing rows were used.

## Rising columns and the join

Take a minor with $h$ left and $k$ right columns. In its Laplace expansion along the right columns, first retain only terms with **exactly** $k$ right monomials. Each right cell uses only right monomials. Any term with more has degree at most $-(k+1)(E-2^{m-1})$, strictly below $-kE-h2^m$ by the definition of $E$. The latter is a lower bound for the surviving degree with exactly $k$ right monomials.

For the right block the degrees of the leading tags form a strictly increasing, strictly convex subsequence of $-E+2^i$, read at $j+r$. Hence the unique highest product pairs larger rows with larger columns (the reverse of the concavity calculation). It also selects the **last** $k$ available rows, since every degree increases with the row and the left degree is independent of that choice. Both permutation and Laplace signs are positive. Together with the left-block result this proves the assertion, including empty blocks with determinant one.

## Scope and check

This optimizes a deletion-universal **offset design**. It does not claim that enough of the prime hits in a particular sieve land on both arms, that any fixed prime prefix has this shape, or that the stronger quantitative minor and valuation estimates of the [one-direction prime construction](https://github.com/eliottcassidy2000/math/blob/719f9df24357a5de3561aef4db13038497a97e81/research/gilbreath-growing-total-positivity-and-smith-lists-shrinking-boxes.md) follow from signs.

Small independent replay at the much smaller experimental base $100n$, checking all fully present minors of all sublists of length at least three, gives 75, 903, 9075 positive tests at $n=5,7,9$ respectively. The proof uses the stated larger base.

```python
from itertools import combinations
from math import factorial
def det(a):
 if len(a)==1:return a[0][0]
 return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in a[1:]]) for j,x in enumerate(a[0]))
for m in range(2,5):
 n=2*m+1;B=100*n;E=(n+1)*2**(m+1)+2**(m-1)
 x=[0]
 for i in range(m):x.append(x[-1]+B**(E-2**(i+1)+1))
 for i in range(m):x.append(x[-1]+B**(2**i))
 c=0
 for j in range(3,n+1):
  for a in combinations(x,j):
   R=[[v-u for u,v in zip(a,a[1:])]]
   while len(R[-1])>1:
    d=R[-1];R.append([abs(v-u) for u,v in zip(d,d[1:])])
   for k in range(1,(j+1)//2):
    for s in combinations(range(j-1),k):
     for t in combinations(range(j-1-s[-1]),k):
      assert det([[R[i][l] for l in t] for i in s])>0
      c+=1
 print(m,n,c)
```
