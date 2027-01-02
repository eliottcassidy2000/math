# A sharp prefix-capacity theorem for balanced Collatz meetings

**Result.** In any half-open interval of length $2^n$, the number of positive starts with fewer than $K$ smaller balanced partners at shortcut time $n$ is
\[
 \ll (1+\log K)K^\sigma\,\Lambda^n (n+1)^{-\gamma}
 \qquad (K\ge1).
\]
Here a partner has the same target and number of odd steps, and need not lie in the interval. For $K=1$ the power of the logarithm of the interval length is **1.068619…**, three times the exponent of the [terminal envelope](https://github.com/eliottcassidy2000/math/blob/2960743480e8789f576084451279cef4c86e3a2a/research/euler-collatz-smaller-join-exception-prefactor.md). The new exponent is sharp for the abstraction retaining all prefix capacities, not asserted sharp for the arithmetic.

The argument also applies to odd starts with only odd partners counted, and to odd starts prime to three with only such partners counted. No termination hypothesis is used.

## 1. Why a rank gives a prefix capacity

Use $T(x)=x/2$ for even $x$ and $(3x+1)/2$ otherwise. A parity word of length $i$ with $j$ ones gives
\[
 2^i y=3^jx+A .
\]
All positive targets in the class $2^i y=A\bmod 3^j$ work. Indeed, reverse the word. An even step doubles; an odd step replaces $v$ by $(2v-1)/3$. The congruence forces integrality in turn (strip the last step, reducing the power of three by one for an odd step). Every integral reverse step gives a positive predecessor of the indicated parity.

At fixed $i,j$ and target class, the order by increasing start is the order by **decreasing** $A$, independent of the positive target. Distinct words cannot tie: the same start at a common target has only one forward word. For the odd version retain words beginning with one. To require starts prime to three, refine the target class to modulus $3^{j+1}$, which determines that condition. The empty prefix is harmless.

If the terminal rank is at most $K$ (smallest is rank one), then so is the rank at every prefix. Any smaller competitor at a prefix follows the actual remaining path, preserving both budgets. Consequently at most $3K\cdot 3^j$ distinct prefixes can occur at each $(i,j)$, or $K\cdot 3^j$ without the unit filter. And a length-$n$ word occurs at most once in the interval: equal parities force divisibility of the start difference by $2^n$.

## 2. A word theorem with a moving boundary

Use natural logarithms. Let $p\in(1/2,1)$ be the unique root
\[
 -p\log p-(1-p)\log(1-p)=p\log3.
\]
Set
\[
 a=\log(p/(1-p)),\quad b=a+\log3,\quad c=3/(2b),\qquad
 \Lambda=3^p,\quad \gamma=c\log3,\quad \sigma=a/b .
\]
Numerically $p=0.6090897679\ldots$, $\Lambda=1.9525837664\ldots$, $\sigma=0.2875868692\ldots$. In particular $\gamma>1$: $p<5/8$ by $8^8<15^5\,3^3$, so $p/(1-p)<5/3<\sqrt3$.

For a family of length-$n$ binary words, let $J_i$ count the ones among the first $i$ letters. Assume the number of distinct prefixes at $(i,j)$ is at most $K3^j$. Write
\[
 S_i=J_i-pi,\qquad D=(\log K)/b,\qquad Z_i=S_i+D+c\log(i+1).
\]
In fact we only need the prefix assumption at $Z_i<0$. The total bound in the opening holds, and **for $u\ge0$ the subfamily with $Z_n\ge u$ gains a factor $(1+u)e^{-au}$**.

Give the letters independent Bernoulli($p$) law for counting. Each prefix has probability $\Lambda^{-i}e^{a S_i}$. Thus the available probability at a fixed negative $Z_i=-h$ is at most
\[
 K3^{J_i}\Lambda^{-i}e^{a S_i}
 = (i+1)^{-3/2}e^{-bh}.
\]
The shift by $c\log(i+1)$ is chosen for this exact power.

We use the following elementary walk estimate from the [logarithmic barrier proof](https://github.com/eliottcassidy2000/math/blob/2960743480e8789f576084451279cef4c86e3a2a/research/collatz-symmetric-logarithmic-barriers-sharp-log-occupancy.md): for a centered Bernoulli walk in either direction, survival above $-x-c\log(1+t)$ through $m$ steps costs at most $C(1+x)/\sqrt{m+1}$ for $x\ge0$. For clarity, the flat-wall estimate follows by stopping at the lower exit or height $\sqrt m$ and applying the mean and square martingales with bounded overshoots. For the moving wall stop also at time $m$. By the flat estimate at the worst wall through each $t$, the stopping time $N$ satisfies $\Pr(N>t)\ll(1+x+c\log(t+1))/\sqrt{1+t}$. Hence both first and second moments of $\log(1+N)$ are $O(1+x)$ by summation by parts. For $x<\sqrt m$ the stopped negative part is at most $1+c\log(1+N)$, so the expected positive part is $O(1+x)$ and the second moment is $O((1+x)\sqrt m)$. The two martingales then bound both upper exit and reaching the time cap by $O((1+x)/\sqrt m)$. Larger $x$ is trivial.

Cut a word at a minimum of $Z_i$, including time zero. If the minimum is negative, fix its time $i$ and value $-h$. In the remaining $m=n-i$ steps let $w=Z_n+h\ge0$. The conditional probability of staying above the minimum and finishing at that specified distance is
\[
 \ll (1+w)(m+1)^{-3/2}.
\]
Indeed the first third must stay above $-c\log(1+t/(i+1))$ in centered increments, which implies the weaker logarithmic barrier above. The final third read backwards with negated increments must stay above $-w$, since the log shift was nondecreasing. These events use disjoint steps. The independent middle third must hit a specified sum, costing $O((m+1)^{-1/2})$ by the binomial maximum atom. Bounded lengths are absorbed in the constant.

To convert back to counting multiply by
\[
 \Lambda^n e^{-aS_n}=\Lambda^n K^\sigma(n+1)^{ac} e^{a(h-w)}.
\]
The possible $h$ at fixed $i$ lie on a unit-spaced grid, as do the possible $w$ for fixed $i,h$. Sum $e^{-(b-a)h}$ over $h>0$ and $(1+w)e^{-aw}$ over $w\ge0$. For the tail $Z_n\ge u$ one may use $w\ge u$ instead. Finally
\[
 \sum_{i=0}^n(i+1)^{-3/2}(n-i+1)^{-3/2}\ll(n+1)^{-3/2}
\]
by splitting at the midpoint. If there is no negative minimum, use the same three-part argument on the entire walk with initial clearance $D$ and end clearance $Z_n$, paying $1+D$ in place of the prefix sum. Since $3/2-ac=\gamma$, both bounds follow.

In particular for fixed $K$ the sum of $x^{-\log_2\Lambda}$ over starts of rank at most $K$ at time $\lfloor\log_2 x\rfloor$ converges. This is an endpoint summability statement, not just a power saving with an arbitrary epsilon.

## 3. Sharpness and a finite check

Take the abstract tree of all paths satisfying $S_i+c\log(i+1)\ge0$ at every prefix. The no-negative-minimum estimate at exact end clearance $w$ gives at most
\[
 C\Lambda^i(i+1)^{-\gamma}(1+w)e^{-aw}\le C'3^{J_i}
\]
prefixes there. Conversely take $j=\lceil pn-c\log(n+1)\rceil$ for large $n$. Every rotation orbit of words with $j$ ones contains a path with $J_i\ge ij/n$ by cutting at a minimum of the centered bridge. The chord lies above the convex boundary $pi-c\log(i+1)$. Thus at least $\binom nj/n\gg\Lambda^n(n+1)^{-\gamma}$ words survive, by Stirling around $pn+O(\log n)$. To obtain capacity constant exactly one, prepend a fixed string of $r$ ones with $3^r\ge C'$ to the tree. So an improvement in order for the arithmetic needs more than these prefix counts.

For a check, at $n=18$ the exact numbers of words of rank at most 1, 2 and 3 are 68835, 106993 and 131983, respectively. In contrast the largest abstract count under the unit-coefficient prefix bound at rank one is 119556: each bin can just keep as many distinct children as allowed, regardless of which parents supplied them.

~~~python
from collections import Counter
N = 18
A = Counter({(0,0):1})
cap = [1]
for i in range(1,N+1):
    B = Counter()
    for (j,r),count in A.items():
        for bit in (0,1):
            m = 3**(j+bit)
            s = ((1+2*bit)*r+bit)*pow(2,-1,m) % m
            B[j+bit,s] += count
    A = B
    cap = [min(3**j, (cap[j] if j<i else 0)+(cap[j-1] if j else 0))
           for j in range(i+1)]
actual = Counter()
for x in range(1,2**N+1):
    y,j = x,0
    for i in range(N):
        bit = y%2
        j += bit
        y = ((1+2*bit)*y+bit)//2
    actual[j,y%3**j] += 1
assert A==actual and sum(cap)==119556
assert [sum(min(K,v) for v in A.values()) for K in (1,2,3)]==[68835,106993,131983]
~~~
