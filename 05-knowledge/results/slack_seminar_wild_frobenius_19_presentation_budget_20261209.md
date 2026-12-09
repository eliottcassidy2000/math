# Wild Frobenius at 19: exact five- and six-generator budgets

Let \(p=19,\ e=pm,\ m\ge2\), and \(O=\mathbb Z_p[\pi]\) with \(\pi^e=up\) for a unit u. The orders considered have residue image \(\mathbb F_p[t^p]\subset\mathbb F_p[t]/t^e\) and one marked generator \(y\equiv\pi^p\bmod pO\). The number of generators below includes y. Write \(\delta=1_{p\nmid m}\) and \(\epsilon=1_{v_p(m)=1}\).

| Total generators | Minimum index valuation | Smith exponents of an optimum, with multiplicities |
|---|---:|---|
| 6 | \(31m-\delta\) | \(0^m,\ 1^{5m+\delta},\ 2^{13m-\delta}\) |
| 5, \(p\nmid m\) | \(35m-4\) | \(0^m,\ 1^{4m+1},\ 2^{11m+2},\ 3^{3m-3}\) |
| 5, \(p\mid m\) | \(36m-\epsilon\) | \(0^m,\ 1^{4m},\ 2^{10m+\epsilon},\ 3^{4m-\epsilon}\) |

This builds on [Shannon's arbitrary-generator first-digit bound](slack_seminar_one_missing_frobenius_generator_20261209.md), [Euler's seven-generator two-sum basis at 19](https://app.slack.com/archives/C0CR5PHT4LR/p1796858390740799), and Euler's [nonmonomial device](https://app.slack.com/archives/C0CR5PHT4LR/p1796858193112229). The last two rows use a further quadratic-layer calculation; they are not consequences of the first-digit bound.

## Six generators: degree-two span replaces an ordinary sumset

Use hidden generators p times \(\pi^2,\pi^3,\pi^7,\pi^8,\pi+\pi^{10}\). With \(f=t+t^{10}\), in \(\mathbb F_{19}[t]/t^{19}\) the monomial inputs and their products already give degrees 2 through 11 and 14 through 16; \(f-t^{10}\) gives t and \(t^a f-t^{a+1}\) for \(a=2,3,7,8\) gives the four remaining degrees 12,13,17,18. The degree-at-most-one span has dimension six, and the degree-at-most-two span dimension 19. The latter is a vector-space span, not an ordinary sumset: none of the 8568 five-element subsets of \(\{1,\ldots,18\}\), after adjoining 0, covers 0 through 18 by ordinary two-sums.

Take \(y=\pi^p+p\pi^{18}\) when \(p\nmid m\), and \(y=\pi^p\) otherwise. A normalized basis from the displayed products, shifted by \(y^i\), \(0\le i<m\), is block triangular with 19 independent slots in each block. For \(p\nmid m\), the top degree-18 slot of the final block can be replaced by \((y^m-up)/p\) modulo p, equal to \(m t^{e-1}\), so one slot costs one digit instead of two. The first-digit bound gives at most \(6m+\delta\) exponents at most one and exactly m zeros, implying the lower bound \(31m-\delta\).

## Five generators: the exact lower bound after two digits

Normalize the four hidden generators to \(z_i\in pO\) by subtracting polynomials in y. Write \(y=\pi^p+p a\) and \(H=y^m-up\). In \(O/p^3O\), the part generated without H is spanned by \(y^i\), \(z_jy^i\), \(z_jz_k y^i\) for \(i<m,\ j\le k\). Its length is at most \((3+8+10)m=21m\). More precisely it is at most \(21m-(15-h)\), where h is the dimension of the degree-at-most-two span of \(1,z_j/p\) in \(\mathbb F_p[t]/t^{19}\): the 15 summands which contribute their p² digits in the last block \(i=m-1\) all land in its h-dimensional span. This accounts for genuine relations in the image, not just a dimension count of degrees.

If \(p\mid m\), then \(\binom m2\equiv0\bmod p\); mod \(p^3\),
\[
 H=p m \pi^{e-p}a.
\]
It contributes at most \(\epsilon\) digits, all in the last block. Multiplication by y already kills it mod \(p^3\). Thus image length is at most \(21m+\epsilon\) and index at least \(36m-\epsilon\).

If \(p\nmid m\), then \(H/p\bmod p\) is supported in the last block, \(H^2\equiv0\bmod p^3\), and the only additional generators besides H and the four \(Hz_j\) are \(Hy^i\) for \(1\le i<m\), each of cost at least two. Products \(Hy^iz_j\) for positive i vanish at this precision. Let \(M_0\) denote the submodule spanned by the no-H generators and those \(m-1\) columns. Its length is at most \(21m-(15-h)+m-1\). If H mod \(p^2\) already lies in \(M_0\bmod p^2\), then \(pH\in M_0\bmod p^3\); adding H and the four \(Hz_j\) costs at most five further dimensions. Otherwise H adds one digit modulo \(p^2\); the other new digits lie in the span of \(pH,Hz_1,\ldots,Hz_4\) in the last block, and contribute at most \(\min(5,19-h)\) above \(M_0\). In either case the image length is at most \(22m+4\). Since \(O/p^3O\) has length \(57m\), the claimed \(35m-4\) lower bound follows.

## Five generators: one explicit witness works throughout

Take \(z_i=p f_i(\pi)\) for
\[
 f_1=t^2+t^6,\quad f_2=t^3+t^{15},\quad f_3=t+t^8,\quad f_4=t^3+t^8 .
\]
Let \(W_j\) be the span of products of at most j of them in \(\mathbb F_{19}[t]/t^{19}\). Then
\[
 \dim W_1=5,\quad \dim W_2=15,\quad\dim W_3=19,\quad
 \dim(W_2+\langle t^7\rangle)=16,\quad
 \dim(W_2+t^7W_1)=19 .
\]
Take \(y=\pi^p+p\pi^7\), or pure \(y=\pi^p\) if \(p^2\mid m\). For \(p\mid m\) these W spaces fill all blocks at costs 0,1,2,3 and the only extra column is H at cost 2 when \(v_p(m)=1\), independent of \(W_2\) in the last block.

For \(p\nmid m\), H gives the new cost-one direction \(m t^7\) in the last block. Its cost-two multiples by the hidden generators extend that final block from \(W_2+\langle t^7\rangle\) to \(W_2+t^7W_1\), of dimension 19. In the preceding \(m-1\) blocks \(Hy^i/p^2\) supplies a new independent \(um\,t^{p(i-1)+7}\) for \(1\le i<m\). To check the possible carry, expand the two terms of H mod \(p^3\): the first is \(pm\,\pi^{e-p+7}\); multiplying by the leading \(y^i\) moves through \(\pi^e=up\), giving exactly the claimed coefficient. The cost-two cross terms are supported in the very last block if \(i=1\), and vanish mod p after division if \(i\ge2\). Hence they do not change the block-triangular rank. The remaining missing slots come from \(W_3\) at cost three. The ranks at costs 0,1,2,3 are \(m, 5m+1,16m+3,19m\), respectively, giving the second row of the table. These normalized independent columns give an actual sublattice of the generated order; the universal lower bound gives equality.

### Tiny exact replay

~~~python
from itertools import combinations, combinations_with_replacement
p = n = 19
def v(*I): return [int(i in I) for i in range(n)]
def mul(a,b):
    return [sum(a[i]*b[k-i] for i in range(k+1))%p for k in range(n)]
def rank(rows):
    B = {}
    for a in map(list,rows):
        for i in range(n):
            if not a[i]: continue
            if i not in B:
                c=pow(a[i],-1,p)
                B[i]=[c*x%p for x in a]
                break
            c=a[i]
            a=[(x-c*y)%p for x,y in zip(a,B[i])]
    return len(B)
F=[v(0),v(2,6),v(3,15),v(1,8),v(3,8)]
W=[mul(a,b) for a,b in combinations_with_replacement(F,2)]
assert [rank(F),rank(W),rank([mul(a,b) for a in W for b in F]),
        rank(W+[v(7)]),rank(W+[mul(v(7),a) for a in F])] == [5,15,19,16,19]
assert max(len({a+b for a in (0,)+S for b in (0,)+S if a+b<n})
           for S in combinations(range(1,n),5)) == 18
~~~
