# A binary prefix algorithm for the best Collatz inverse return, and a sharp isolation gap

Use [Plasma's unit-source problem](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L1-L60). Let $U$ consist of positive integers coprime to 6. Put $S(y)=(3y+1)/2^{v_2(3y+1)}$ and let $H_n$ sum the exponents on $n$ successive odd returns, with repeats allowed. For fixed target $z\in U$, minimize
$$D_n(y)=3^ny/(2^{H_n(y)}z),\quad y\in U,\quad S^ny=z.$$
Write $a_n$ for the minimum. The pinned source already has existence, uniqueness and strict improvement. Below is a direct algorithm with no enumeration of inverse words.

## The next winner from the previous one

Start with $x=z,K=0$. At stage $n\ge1$ let $(x,K)$ be the winner and duration at depth $n-1$. Perform these tests **in order**:

1. For $j=\min(K-n,\lfloor\log_2 x\rfloor-1),\ldots,1$ in descending order, take the binary prefix $x\mathbin{\mathrm{div}}2^j$. If it equals $3y$ for $y\in U$, test $(S^ny,H_n(y))=(z,K-j)$. On the first success return $(y,K-j)$.
2. If none succeeds, use $((2^a x-1)/3,K+a)$ at the smallest positive $a$ giving an integral unit predecessor.

This is polynomial in $n$ and the bit length of $z$ for a single target. It computes $a_n$ and the adjacent ratios exactly. It does not give a polynomial-size target bank as $z$ varies, nor decide convergence of individual orbits.

**Proof.** A direct unit predecessor exists with $a\le4$: pick the required parity modulo 3, and among its first two exponents the two numerators cannot both be divisible by 9. The shortest eligible exponent gives the best direct value, strictly below $a_{n-1}$. For any improving $y$ let $j=K-H_n(y)$. Since deleting its first odd return gives a competitor at depth $n-1$,
$$3y\,2^j < x \le (3y+1)2^j.$$
Equality on the right is equivalent to $Sy=x$, by uniqueness and oddness. For $j\le0$ there is no integer strictly between these two endpoints. For $j>0$ equality is impossible by oddness of $x$, so the prefix must be exactly $3y$. Conversely each passing test improves. The improvement as a proportion of $a_{n-1}$ is $(x\bmod 2^j)/x$ in the prefix case and $2^{-a}/x$ in the direct case. Every passing prefix beats every direct predecessor. The remainders strictly increase between successful cuts, since the shorter cut has an odd quotient. This proves the algorithm inductively, including uniqueness.

An update increases $K$ by at most four, and multiplies $x$ by at most $16/3$. Thus there are $O(n^2)$ cuts through depth $n$ and $O(n^3)$ odd-return operations on $O(n+\log(2z))$-bit inputs. The total number of bits discarded by **successful** cuts is at most $3n$, since their lengths subtract from $K$, direct moves add at most four and the final $K$ is at least $n$. In each forward test the value grows by at most a factor two per step. Even the number of individual halving steps per test is $O(n+\log(2z))$ by telescoping the factors $3+1/y\le4$.

## All improvers, not just the best one

For two improving starts $u,v$ with $D_n(u)<D_n(v)$ put $h=H_n(v)-H_n(u)$. The same deletion gives
$$u < 2^{-h}v < u+1/3.$$
Thus $h\ge2$ and $v\ge4u+1$. Write $B(y)=a_{n-1}-D_n(y)>0$. The difference of the two values is at least $D_n(v)/v$ by integrality of $v-2^h u$, while $B(v)\le D_n(v)/(3v)$. Therefore $B(v)\le B(u)/4$. In particular:

* Any nonwinner has $D_n(v)-a_n\ge 3(a_{n-1}-a_n)/4$, including those that do not improve.
* The factor $1/4$ for residual improvement is sharp already at depth one: $z=11$, direct unit predecessors $7,29$ of exponents $1,3$.
* If the winner is $u$, the sum of $y^{-s}$ over **every** improving source is at most $u^{-s}/(1-4^{-s})$ for every $s>0$.

## On a hypothetical escaping component

Let $D(y)=\prod_{i\ge0}(1+1/(3S^iy))^{-1}$ and let $d_b$ be the least $D$ on the odd unit level $b$, with levels increasing along $S$. Use the [source's strict level winners](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L134-L220). Define improvers by $D(y)<d_{b+1}$, not by the separate [two-sided optimizing orbit test](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L870-L905).

The isolation and spacing conclusions hold literally: any finite comparison of level-$b$ sites and their successors with the two level winners can be transported to a common later odd target. The common infinite tail cancels and the numbers of odd steps from the two levels differ by one. In particular all improving sites apart from direct predecessors of the next winner $x$ lie below $x/6$, each read from a binary prefix of $x$. This is a necessary list, **not** an effective membership oracle on escape. The spacing bound and the [critical one-per-level packing](https://github.com/eliottcassidy2000/math/blob/3ead7875b7475bbb1dff4536206018265f356def/research/collatz-finite-balanced-image-packing-and-critical-phase-reciprocals.md) now give
$$\sum_C\sum_b\sum_{y\ {\rm improving\ at}\ (C,b)} y^{-\theta}<\infty,\qquad \theta=H_2(\log_3 2).$$
Indeed the extra mass factor is at most $1/(1-4^{-\theta})$. This does not bound all visitors or all adjacent boundary failures.

## Independent finite check

200 unit targets through 600, depths 1 through 10: 2000 matches against a separate six-exponent tree search, including 89 prefix wins. The search is only a check, not an assumption that all optimal exponents are at most six. At target 19 the third winner 709 has prefix $709\mathbin{\mathrm{div}}4=177=3\cdot59$ and 59 wins at depth four. A shorter physical clock replaces a direct predecessor.

```python
from math import gcd
def land(y,n):
    t=0
    for _ in range(n):
        w=3*y+1
        a=(w&-w).bit_length()-1
        t+=a
        y=w>>a
    return y,t
def cuts(z,x,K,n):
    for j in range(min(K-n,x.bit_length()-2),0,-1):
        y,b=divmod(x>>j,3)
        if not b and gcd(y,6)==1 and land(y,n)==(z,K-j):
            return y,K-j,True
    for a in range(1,5):
        y,b=divmod(x<<a,3)
        if b==1 and gcd(y,6)==1:
            return y,K+a,False
    raise AssertionError
def tree(z,n):
    if n==0:return [(z,0)]
    A=[]
    for a in range(1,7):
        t,b=divmod(z<<a,3)
        if b==1 and gcd(t,6)==1:
            A.extend((y,k+a) for y,k in tree(t,n-1))
    return A
cnt=side=0; ex=[]
for z in range(1,601,2):
    if z%3==0:continue
    x,K=z,0
    for n in range(1,11):
        old=x
        x,K,b=cuts(z,x,K,n)
        u,j=min(tree(z,n),key=lambda pair:pair[0]<<(6*n-pair[1]))
        assert (u,j)==(x,K)
        cnt+=1;side+=b
        if b and len(ex)<4:ex.append((z,n,old,x,K))
print(cnt,side,ex)
```
