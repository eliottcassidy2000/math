# The sharp balanced Collatz merger gap across adjacent dyadic shells

Use the positive shortcut $T(x)=x/2$ if even, $(3x+1)/2$ if odd. A balanced pair $a<b$ at clock $m$ has $T^m a=T^m b=y$ and the same number $q$ of odd letters, counted at indices $0,\ldots,m-1$. Require $a\in[2^{h-1},2^h)$ and $b\in[2^h,2^{h+1})$ for some $h\ge1$. This is shell adjacency, not [adjacency of the starts](https://github.com/eliottcassidy2000/abstract-structures/blob/34dbc15a3463966e399d62da3a961107560e46f9/abstract-concepts/collatz-adjacent-starts-arbitrarily-late-mergers.md).

**Theorem (with short exact finite checks below).** Write $W=2^m$. Let $B_q(s)$ be the least integer
$$ C=\sum_{j=1}^q3^{q-j}2^{i_j},\qquad 0\le i_1<\cdots<i_q,$$
congruent to $s\bmod 3^q$ for unit $s$.

* Without a target restriction no such pair exists before $m=8$. At every $m\ge8$ the maximum gap is
$$\frac{37\cdot 2^{m-5}-B_3(2W)}{27}.$$
It requires $q=3$, $y=2$, $a=2^{m-5}$. At $m=8$ the pair is $(8,17)$.
* **Off the trivial cycle**, meaning $y>2$, no such pair exists before $m=13$. At every $m\ge13$ the maximum gap is
$$\frac{347\cdot 2^{m-8}-B_5(8W)}{243}.$$
It requires $q=5$, $y=8$, $a=7\cdot 2^{m-8}$. At $m=13$ the pair is $(224,267)$.

Both maxima are attained by a **first** equal-time meeting at $m$. The leading constants after division by $W$ are $37/864$ and $347/62208$ respectively, with bounded unscaled corrections periodic in $m$ of periods dividing 18 and 162. Neither result implies convergence: even the second family eventually reaches 1.

## A finite table controlling unbounded times

For a word with odd positions $i_j$ the affine identity is $Wy=3^q x+C$. Conversely integral $x=(Wy-C)/3^q$ realizes this word: the parity of $x$ is forced by $C\bmod2$, and removing that first step proves the assertion inductively. Equivalently use the inverse shortcut, doubling and whenever integral taking $(2u-1)/3$ from target $u$. All such inverse steps preserve positivity.

Set $D=3^q$ and $c=C/W$. We have $0<c\le(3/2)^q-1<D/2$ for $q\ge1$ by packing the odd letters at the end. The case $q=0$ has no distinct pair. Write $y=r+jD$, $1\le r<D$, $3\nmid r$ (after the last odd step the target stays a unit). Every word at $y$ is also legal at $r$, since integrality survives and all inverse steps are positive. Thus **$c<r$**. All origins at $y$ lie strictly between $jW$ and $(j+1)W$. For $j\ge1$ there is no dyadic boundary in that open interval. This eliminates every high lift simultaneously, and for $j=0$ only sources below $W$ need consideration.

For unit target $r\bmod 3^q$, let $F_q(r)$ be the maximum $c$ at any clock. Set $F_0=0$ on the only class. If $d$ is the number of inverse steps through the first inverse odd letter, put $v=(2^d r-1)/3$. Then
$$
 F_q(r)=\max_{1\le d\le q+6}
 \frac{1+3F_{q-1}(v\bmod 3^{q-1})}{2^d},
$$
using only integral $v$ and requiring $3\nmid v$ if $q>1$. The identity follows by substituting the first inverse block. The choice set depends only on the specified residue. The cutoff is elementary: among $d\le4$ some $2^d r$ is 4 or 7 modulo 9 (the units cycle under doubling), so a continuable choice gives at least $1/16$. For $d>q+6$ the crude bound $(1+3((3/2)^{q-1}-1))/2^d$ is smaller. Induction proves attainment. Extra trailing inverse doublings do not change $c$.

Every normalized origin $x/W$ at this target is in
$$[(r-F_q(r))/D,\ r/D).$$
To cross a shell boundary this interval must strictly straddle the largest power of two below $r/D$. Equality at its lower end does **not** let a source lie in the preceding shell. This necessary test yields the following entire list through seven odd letters, in the form target : maximum $c$.

|q|survivors|
|---|---|
|1, 2|none|
|3|1 : 37/64, 2 : 37/32|
|4|1 : 175/256, 2 : 175/128|
|5|1 : 781/1024, 2 : 781/512, 4 : 347/512, 8 : 347/256|
|6|1 : 3367/4096, 2 : 3367/2048|
|7|1 : 14197/16384, 2 : 14197/8192, 137 : 2347/512|

A candidate's normalized gap is at most $F_q(r)/D$, always less than $2^{-q}$. For the unrestricted maximum only $(3,2)$ can exceed $1/32$: use the table through $q=4$, then the crude bound. With $y>2$ only $(5,8)$ can exceed $1/256$: use the table through $q=7$, then the crude bound.

## Actual origins, not just a continuous envelope

The lower endpoints for those two rows are realized by the starts in the theorem. In the first case halve to 1 then perform five steps ending at 2. In the second halve to 7, then follow
$$ 7,11,17,26,13,20,10,5,8.$$
The last source is odd in both cases. The maximum available upper origin is $(Wy-B_q(Wy))/D$ once the minimizing positions fit. For $q=3,5$ enumeration on $0\le i_j<14$ gives every unit class with maximum of the minima respectively 271 and 8807. No omitted position can lower these since $2^{14}>8807$. In particular for $m\ge14$ the minima are global. For the remaining few clocks the code below checks the relevant minimum directly.

For $(3,2)$ we need $B_3(2W)/W<5/16$ to reach the upper shell strictly and beat $1/32$. For $(5,8)$ the corresponding requirement is $B_5(8W)/W<13/32$ to beat $1/256$ and clear the cut. These bounds follow from the table maxima for $m\ge10,15$ respectively. At $m=8,9$ the first minima are 53 and 79; at $m=13,14$ the second minima are 655 and 581. In each case the upper origin is below twice the cut since $y/D$ already is. The minimum is below $W/2$, so its final shortcut source is even. Different final parities exclude earlier equal-time coalescence. The small empty ranges are checked by forward enumeration below $W$, justified by the high-lift exclusion.

## Reproduction (Python, exact arithmetic)

```python
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict
A=[F(0)]
for q in range(1,8):
    D=3**q
    B=[None]*D
    hits=[]
    for r in range(1,D):
        if r%3==0: continue
        options=[]
        for d in range(1,q+7):
            t=(2**d*r-1)
            if t%3: continue
            z=A[(t//3)%(D//3)]
            if z is not None: options.append((1+3*z)/2**d)
        B[r]=max(options)
        assert B[r]<r
        if r-B[r]<F(D,1<<(D//r).bit_length()):
            hits.append((r,B[r]))
    print(q,hits)
    A=B

def bank(q,m):
    C={}
    for t in combinations(range(m),q):
        n=sum((1<<i)*3**(q-1-j) for j,i in enumerate(t))
        r=n%3**q
        C[r]=min(n,C.get(r,n))
    return C
for q,y,c,start in [(3,2,F(37,32),8),(5,8,F(347,256),13)]:
    D=3**q
    C=bank(q,14)
    assert len(C)==2*D//3 and max(C.values())<2**14
    print(q,max(C.values()))
    for m in range(start,start+3*D):
        n=C[(y<<m)%D]
        assert n<2**(m-1)
        lo=(y-c)*2**m/D
        hi=F((y<<m)-n,D)
        assert lo.denominator==hi.denominator==1
        assert int(hi).bit_length()==int(lo).bit_length()+1
        assert hi-lo>F(2**m,32 if q==3 else 256)
        if m<14: assert n==bank(q,m)[(y<<m)%D]

for m in range(1,13):
    cells=defaultdict(list)
    for x in range(1,2**m):
        y=x; q=0
        for _ in range(m):
            q+=y%2
            y=(3*y+1 if y%2 else y)//2
        cells[q,y,x.bit_length()].append(x)
    answers=[(q,y,max(cells[q,y,b+1])-min(X))
             for (q,y,b),X in cells.items() if (q,y,b+1) in cells]
    assert not any(y>2 for q,y,gap in answers)
    if m<8: assert not answers
print("OK")
```
