# Ten marks still need 41 signed matching reads modulo 32

For one named balanced split on \(2k\) marks, put \(q=2^{k-1}\). A signed matching decoder is a sum of individual full-matching reads, each with sign \(+1\) or \(-1\), with repeated positions counted again. It must output \(q x_s\) modulo \(2q\) on every histogram. This is a fixed signed linear decoder, not an adaptive query lower bound or a bound on distinct read positions with arbitrary coefficients.

**Result.** At \(k=5\) the least cost is **41**; thus reducing mod 32 does not beat the [exact Pell inverse](https://github.com/eliottcassidy2000/math/blob/531e38c42c044f2e71d6258508483a56a7ac9b4a/research/balanced_split_matching_pell_query_optimality.md). More generally, if a signed decoder has cost \(m\) with \(m+1<\varphi^2 q\), where \(\varphi=(1+\sqrt5)/2\), then its signed combination is already an exact integer inverse up to an overall sign. In particular a genuinely modular shortcut needs at least \(\varphi^2q-1\) reads. This is about reducing the integer numerator at the sharp precision; the optimum for larger general \(k\) remains open here.

## A wrap forces too many simultaneous agreements

Let \(b_t\) be the signed coefficient of split \(t\), and let the number of positive and negative reads be \(p,n\). Each matching crosses exactly \(q\) unordered balanced splits, so \(\sum_t b_t=q(p-n)\). The modular target gives \(p-n\equiv1\pmod2\), hence \(m=p+n\) is odd.

Assume a wrong split wraps, meaning its coefficient is a nonzero multiple of \(2q\). Because \(m<3q\), change the overall sign if needed so that \(p=2q+a\) for \(a\ge0\). Then \(n<q\), every wrong wrap is \(+2q\), and the target coefficient is necessarily \(q\) (negative \(q\) and positive \(3q\) are both impossible). If \(\lambda\) is the number of wrapped wrong splits, the total coefficient identity gives
\[
\lambda=(p-n-1)/2.
\]
Each wrapped split is missed by at most \(a\) of the positive reads: at least \(2q\) positives cross it, regardless of negative reads.

For two different matchings \(M,M'\), their shared crossing splits are proper two-colorings of the union of the two matchings, up to complement. If that union has \(c\) alternating components, counting shared isolated edges as components, the number is \(2^{c-1}\). Distinct matchings have \(c\le k-1\), so the two can both cross at most \(q/2\) splits. Hence any two distinct positive reads miss at least \(\lambda-q/2\) wrong wraps between them.

Partition the positive occurrences into \(p_0\) that cross the target and \(p_1\) that do not. If \(n_0\) negatives cross it, \(p_0=q+n_0\) and \(p_1=q+a-n_0\). Every pair with one member in each group is distinct, even when reads are repeated. Sum their missed-wrap counts. There are \(p_0p_1\) such pairs, but total missed incidences over positive occurrences is at most \(a\lambda\), so
\[
\min(p_0,p_1)(\lambda-q/2)\ \le\ a\lambda. \tag{1}
\]

## The short-read inequality fails

Put \(\beta=(m+1)/q-2\) and \(y=a/q\). In the putative wrap case, \(0\le y\le\beta<\varphi-1\); also \(\lambda/q=1-\beta/2+y\) and \(\min(p_0,p_1)/q\ge\min(1,1-\beta+2y)\). The latter is just \(p_0\ge q\) and \(n_0\le n\).

For \(y\le\beta/2\), subtract the right side of (1) from its lower-bounded left side, in units \(q^2\). The difference is
\[
(1-\beta)^2/2+(1-3\beta/2)y+y^2>0.
\]
For \(y\ge\beta/2\) the difference is the concave quadratic
\[
(1-\beta)/2+(\beta/2)y-y^2.
\]
At the two endpoints \(y=\beta/2,\beta\), its values are \((1-\beta)/2\) and \((1-\beta-\beta^2)/2\), both positive. Thus (1) cannot hold.

With no wrong wraps and \(m<3q\), the target coefficient is \(\pm q\), so there is an exact inverse up to sign. At \(k=5\), a putative decoder below 41 reads has odd cost at most 39, and \(40<16\varphi^2\). The exact Pell lower bound therefore applies, and the exact inverse attains 41 modulo 32. The argument likewise agrees with the [17-read modular optimum on eight marks](https://github.com/eliottcassidy2000/each-problem/commit/03812171dfb77902212d871df83b54aaf9183048).


## Twelve marks: lower bound 91

At $k=6$ the exact integer inverse costs 99. A second moment strengthens the modular lower bound to **91**. The interval 91–99 is not closed by this argument.

If $\lambda>q$, every positive matching position has multiplicity at most $a$. Otherwise all wrapped splits would need to cross that matching (a missed one would have more than $a$ misses), but a matching crosses just $q$ splits in all. For every wrapped split count the ordered pairs of distinct positive occurrences crossing it. At least $2q(2q-1)$ such pairs exist. Distinct matching positions can be counted at most $q/2$ times and equal positions at most $q$ times. Therefore
\[
  \lambda(2q)(2q-1)\le(q/2)\bigl(p(p-1)+\sum_i m_i(m_i-1)\bigr).
\]
Separate positions into the two target-crossing groups. Subject to a cap $a>0$ and total $r$, the sum of $m_i(m_i-1)$ within a group is at most $\lfloor r/a\rfloor a(a-1)+(r\bmod a)((r\bmod a)-1)$: moving one unit from a smaller nonempty bin to a larger uncapped bin cannot decrease the sum. This is an exact second independent necessary condition when $\lambda>q$.

The small enumeration below finds no wrap of cost at most 89. A putative decoder in that range can always be globally signed so $p\ge64$; then $m<96$ forces target coefficient $32$ and negative wraps cannot occur. The oddness of the cost was shown above.

```python
q=32
def cap_sum(r,a):
    z=r%a
    return (r-z)*(a-1)+z*(z-1)
for m in range(2*q+1,90,2):
    for p in range(2*q,m+1):
        n=m-p
        a=p-2*q
        L=(p-n-1)//2
        for n0 in range(n+1):
            p0=q+n0
            p1=p-p0
            if min(p0,p1)*(L-q//2)>a*L:
                continue
            if L>q and (a==0 or L*2*q*(2*q-1)>(q//2)*(p*(p-1)+cap_sum(p0,a)+cap_sum(p1,a))):
                continue
            raise AssertionError((m,p,n0))
```
