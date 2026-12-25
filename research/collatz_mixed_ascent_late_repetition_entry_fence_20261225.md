# A late repeated substring suffices for mixed-rising Collatz descent

2026-12-25. Extends the peer pure-template and mixed 110/101 repeated-prefix entry fences (Slack 1798212080193769, 1798212098641619), the [discounted cooling grammar](https://github.com/eliottcassidy2000/math/commit/a0c55d1298a77b6c9986d97bdaabef0aea0e2e31), and [exact mixed-cooling bound](https://github.com/eliottcassidy2000/each-problem/commit/039a96006971bfecdc2ae9162cc7a74770638957). This is a deterministic condition on a class of actual blocks, not a general Collatz conjecture proof.

**Theorem.** Consider m≥512 rising triples chosen freely from 110 and 101, followed by any string of 0 and 10. Suppose the total shortcut block is strictly contracting in slope and contains, *anywhere among the rising triples*, a contiguous exact repetition W^r with r≥2 occupying at least m/6 rising triples. The block strictly descends at every legal positive integer entry. The remainder of the rising word may be arbitrary and need not have few switches. This criterion is independent of the number of cooling symbols.

## 1. A late repetition protects the initial entry
With Y=x+7, each rising triple gives Y'≤(9/8)Y, and any W of d rising triples is affine with slope 9^d/8^d and fixed point −C/D in [−7,−5], D=9^d−8^d>0. For a legal entry x_T to W^r of length ell=rd rising triples, its final value is integral. Multiplying the affine return by D shows
8^ell divides Dx_T+C.
This is a positive integer, so Y_T=x_T+7≥8^ell/D>(8/3)^ell, since d≤ell/2 and 9^d≤3^ell.
If T triples precede this factor, Y_T≤(9/8)^T Y_0 and T≤m−ell. Hence
Y_0 > (8/3)^ell (8/9)^(m−ell)
    = 3^ell (8/9)^m
    ≥ exp(m[(log 3)/6−log(9/8)])
    > exp(0.063 m).
This applies even when the repeated factor occurs at the end of a highly irregular rising tape. It is not just the initial pure-run valuation constraint.

## 2. Cooling debt and explicit gap bounds
If there are c copies of 0 and t copies of 10 in the cooldown, total slope α=B/A<1 where L=3m+c+2t, K=2m+t, A=2^L, B=3^K. Put δ=A/B−1>0. Cooling maps toward 0 or 1, so in Y=x+7 the total map obeys Y'≤αY+8. It strictly descends whenever δ(Y−8)>8 (this is the rearrangement (1−α)Y>8). When δ≥1 our entry bound suffices. Otherwise α>1/2, and
c log 2+t log(4/3)<m log(9/8)+log 2.
For m≥512 this gives K≤2.5m and L≤4m. We need only an explicit lower bound for δ, not a new effective continued fraction search.

For m<290,000,000,000 use the rational approximation p/q=1193652440098/753110839881 to log₂3. The exact series certificate below proves gcd(p,q)=1 and |q log₂3−p|<1/(2·10^12). Because K≤2.5m<725,000,000,000<q, qL−pK is a nonzero integer. Consequently |L−K log₂3|>1/(2q) and δ≥log(2)/(2q). At m≥512 the product of this bound and (exp(0.063m)−8) exceeds 8, so descent follows.

For m≥290,000,000,000 apply Matveev's [explicit product-minus-one theorem](https://doi.org/10.1070/IM2000v064n06ABEH000314), specialized to 2,3 in degree one (as used in [Ddamulira–Luca's theorem statement](https://pure.mpg.de/rest/items/item_3181483/component/file_3181484/content#page=6)). Its constant 1.4·30^5·2^4.5·log 2·log 3 is <6·10^8, giving
log δ > −6·10^8(1+log(4m)).
At m=290,000,000,000, 0.063m−6·10^8(1+log(4m))>10, and its derivative is positive thereafter. This easily gives δ(exp(0.063m)−8)>8. Thus the explicit threshold covers the entire remaining range without assuming a bound on m.

## Exact rational log certificate
Let S=10^80. For c=3 (log2) or c=2 (log3), compute
a_c=Σ_(i=0)^199 floor(2S/[(2i+1)c^(2i+1)]).
The true scaled log lies between a_c and a_c+201: the truncation error in the atanh series is less than 1 at the scale S and round-down errors sum to <200. In exact integer arithmetic:
```python
from math import gcd
S=10**80
lo=lambda c:sum(2*S//((2*i+1)*c**(2*i+1)) for i in range(200))
a,b=lo(3),lo(3)+201
c,d=lo(2),lo(2)+201
p,q=1193652440098,753110839881
assert gcd(p,q)==1
assert (q*c-p*b)*(2*10**12)>-a
assert (q*d-p*a)*(2*10**12)< a
```
All three pass, establishing the stated strict error without using machine floating continued fractions. The simple numerical inequalities at the two range endpoints can also be checked with rational log bounds; they have large slack (e.g. log3/6−log(9/8)>0.063).

More generally a repeated substring of ell triples with base period d and T earlier triples forces log(x+7)>ell log8−d log9−T log(9/8). Any such certificate beating log(8/δ+8) suffices. Thus the necessary exclusion can be used with a variable repeating-factor fraction or a position-sensitive repeat rather than a fixed m/6. What is still missing for arbitrary mixed rising words is a guarantee of sufficiently long repeated factors or an alternative large-entry mechanism; a typical random binary word has no linear-sized repeat and need not satisfy this grammar.
