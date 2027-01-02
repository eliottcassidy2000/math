# The sharp constant is three for the four-site folded-difference test

Let $F(W)$ be the maximum size of a strictly increasing integer list of span at most $W$ times its smallest consecutive gap such that **every four entries** with successive gaps $u,v,w$ pass
$$u|w-v|>v|v-u|,\qquad\text{equivalently}\quad |w/v-1|>|v/u-1|.$$
This is the positive two-by-two minor of the gap row and its first absolute-difference row. The [previous bounds](https://github.com/eliottcassidy2000/math/blob/5c8c6e3c7c6c9ebf6ce407adef8093f74660bbdd/research/gilbreath-four-site-absolute-minors-force-double-exponential-span.md) had constants 1 and 4. In fact
$$F(W)=3\log_2\log_2 W+O(1).$$
The upper bound holds over the reals. The three slots are not interchangeable: **two** come from the shrinking side, **one** from the growing side.

## Upper bound

Write $x_0<\dots<x_{N-1}$. Let $j$ be the earliest last index of a triple $a<b<j$ with $x_j-x_b\ge2(x_b-x_a)$, or $N$ if absent. On the right, fix this $a,b$ if they exist. For $i\ge j$ the ratios $z_i=(x_i-x_b)/(x_b-x_a)$ start at least at 2 and satisfy $z_{i+1}>z_i+z_i^2$ by the quadruple $a,b,i,i+1$. Since $z_i\le W$, this contributes at most $1+\log_2\log_2 W$ sites.

On the first $j$ sites rescale the first gap to one. Put $T_i=x_{j-1}-x_i$ and $g_i=x_{i+1}-x_i$. Then $T_1\le2$ and $T_{i+1}\le(2/3)T_i$ by the definition of the turn, hence $T_7<1/4$ when defined. Now for $i\ge7$ with $i+2<j$ use the quadruple $0,i,i+1,i+2$. Since $u=x_i-x_0\ge1$, either
$$g_{i+1}<g_i^2/u,\quad\text{or}\quad g_{i+1}>2g_i-g_i^2/u.$$
In the first case $T_{i+2}\le 2g_{i+1}$, and in the second $T_{i+2}=T_{i+1}-g_{i+1}\le 2g_i-g_{i+1}$. Thus **both** give $2T_{i+2}\le(2T_i)^2$. This avoids the previous thinning to every third site. While $7+2r\le j-2$ we have
$$1/W\le T_{7+2r}\le 2^{-1-2^r}.$$
So $j\le10+2\log_2\log_2 W$ for $W\ge 2$, proving the upper bound with additive 11.

## A matching integer construction

For $m\ge1$ take $g_0=1/8$, $g_{i+1}=g_i^2/64$ (new notation), and $e_i=g_i^2/4$. Starting at zero append $m$ pairs of consecutive gaps
$$g_i,\quad 2g_i-e_i\qquad(0\le i<m).$$
From the last point append a scaled copy of the increasing ladder, with new offsets
$$\frac{g_m}{2^{2^m}}\left(2^{2^j}-2\right),\qquad 1\le j\le m.$$
The whole span is less than 1. After pair $i$ the remaining length is at most $4g_{i+1}=e_i/4$ by backward induction. Multiply by $2^{10\cdot2^m-6}$ to clear all denominators, since $g_i=2^{6-9\cdot2^i}$. The resulting $3m+1$ sites have span ratio below that multiplier.

To check **arbitrary deletions**, classify by the first elementary gap of the middle interval $v$.

* If it is the first half $g$ of a pair $(g,2g-e)$ and $v=g$, then $u>g$ (there must be an earlier gap) and $w\ge2g-e>2g-g^2/u$, as $u<1$. This is the near-doubling branch.
* If $v$ starts there and consumes both halves, then $v\ge g$ and $u>v$ because any previous gap dwarfs the entire remaining tail. Thus $w\le e/4<v^2/u$ suffices.
* If $v$ starts with $2g-e$, then $2g-e\le v\le2g-3e/4$, $u\ge g$ and $w\le e/4$. For $v\le u$, again $w<v^2/u$. For $v>u$, we have $2-v/u\ge3e/(4g)>w/v$.
* If $v$ starts on the final ladder, use unscaled coordinates $2,4,16,\ldots$ there. Every earlier elementary gap in these units is at least two. With $c$ the unshifted ladder coordinate at the end of $v$, $c\ge4$, $v<c$ and $w\ge c^2-c>\max(2v,v^2/u)$. This works whether $u$ crosses the join or not.

These exhaust the possibilities. Choosing the largest $m$ allowed by the multiplier gives the claimed leading constant. It describes a universal-deletion requirement in one construction of prime-gap minors, **not** a bound on actual prime runs or a solution of the Gilbreath conjecture.

Independent direct checks of all four-site subsets for $1\le m\le9$ (20,475 tests at the last size):

```python
from itertools import combinations
from math import comb
for r in range(1,10):
 D=2**(10*2**r-6);h=D//8;x=[0]
 for i in range(r):
  e=h*h//(4*D);assert e*4*D==h*h
  x+=[x[-1]+h,x[-1]+3*h-e]
  h=e//16
 assert h==2**(2**r)
 x+=[x[-1]+2**(2**i)-2 for i in range(1,r+1)]
 assert len(x)==3*r+1 and x[-1]<D
 assert all((b-a)*abs(d-2*c+b)>(c-b)*abs(c-2*b+a) for a,b,c,d in combinations(x,4))
 print(r,len(x),comb(len(x),4),min(y-x for x,y in zip(x,x[1:])))
```
