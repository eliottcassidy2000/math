# A computable curved-barrier correction for finite first-return graphs

Use the [finite graph in the pinned source](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L907-L1047). For the shortcut $T$ on positive integers, take $I_n=\{x\le2^n:3\nmid x\}$. Draw first positive return arrows to $I_n$ of duration at most $n$. Choose a forward-closed set with injective arrows (sinks allowed), maximizing the product of $q(x)=(4x+2)/(4x+1)$, with optional fixed forbidden sites. Denote the maximum by $M_n$. The source supplies the limit and a one-sided correction $C_n=(1-(29/30)^n)^{-15}$.

Here is a rational replacement with relative overhead
$$O(2^{-(1-\theta)n}n^{-3/2}),\qquad\theta=H_2(\log_3 2).$$
This controls possible **increases**, not the unknown date of a late decrease. It supplies no lower approximation.

## Finite occupied cells

Set $B_0=1$. For $k\ge1$, $1\le j\le k$, put
$$d_j=10+2\lceil\log_2(1+\min(j,k-j))\rceil.$$
Count the binary words of length $k$ with $3^{J_j}2^{d_j}>2^j$ for every prefix, where $J_j$ counts ones. Call this count $F_k$. Set
$$B_k=\min\left(2^k,F_k+\sum_{1\le j\le k,\ d_j\le k}B_{k-d_j}\right).$$

Each feasible set at any level $n\ge k$ has at most $B_k$ sites in $I_k$. Indeed it restricts to a feasible set there by splitting each shorter return at intermediate visits. For any fixed $j\le k$, selected starts landing back in $I_k$ after $j$ steps have distinct selected images: trace unique incoming arrows backwards for exactly that duration. This is the source's duration argument applied at all prefix times. The signed identity
$$T^j x=T^j(x-2^k)+2^{k-j}3^{J_j(x)}\le2^{k-j}3^{J_j(x)}$$
uses that nonpositive integers stay nonpositive. A first failed word test at $j$ thus lands in $I_{k-d_j}$, or is impossible when $d_j>k$. One bound at each time covers **all** odd counts there. Unstopped starts have distinct parity words by the shortcut parity bijection. This proves the recursion for the actual finite graph, even for vertices without outgoing edges.

By the [symmetric curved ballot estimate](https://github.com/eliottcassidy2000/math/commit/78df8855c0d2db1cb13cfe783819ab46fd3a6f21), $F_k=O(2^{\theta k}(1+k)^{-3/2})$. Indeed with $\alpha=\log_3 2$ the barrier is $J_j-\alpha j>-\alpha d_j$, bounded below by a constant minus a fixed logarithm of distance to the nearer end. Under the $\alpha$-tilt the first and reversed last thirds cost $O(k^{-1/2})$ and $O((1+s_+)k^{-1/2})$ for proposed final displacement $s>-10\alpha$, and the middle point mass costs $O(k^{-1/2})$. Undo the tilt and sum the exponentially decaying endpoint weights. For large $k$, all $d_j\le k/2$ and the normalized recursion multiplier is at most
$$2^{3/2}\cdot2\cdot2^{-10\theta}\sum_{l\ge1}l^{-2\theta}<1/2$$
by $\theta>0.9$ and integral comparison. Hence $B_k$ has the same upper bound.

## Monotone rational product

For $k\ge2$ use
$$D_k=\min\{C_{k-1}/C_k,\ (1-B_k/2^{k+1})^{-1}\}.$$
The first term strictly bounds $M_k/M_{k-1}$ by the source proof (also under fixed exclusions). The second does too: the new sites have $\log q(x)<2^{-k-1}$ and $e^u<(1-u)^{-1}$ for $0<u<1$. Thus
$$M_n C_{2n}\prod_{k=n+1}^{2n}D_k$$
decreases strictly with $n$: the removed $D_{n+1}$ pays for the increase of $M_n$, and the last two new factors telescope against $C_{2n}$. The correction is no larger than $C_n$, and its logarithm has the claimed order by the bound for $B_k$ and $(29/30)^2<2^{\theta-1}$. The counts take polynomially many extra integer operations in $n$; there is no need to construct the graph at $2n$.

## Critical physical inverse clocks

For comparison, on [the binary inverse clock language](https://github.com/eliottcassidy2000/abstract-structures/commit/5ebd61f327b0547a0c50d1fa2919cd84e6bf342e) start at $z>0$ and write $x_j=(2^{a_j}x_{j-1}-1)/3$, $r_j=2^{\sum_{i\le j}a_i}/3^j$. Then $x_j/r_j=z-\sum_{i\le j}1/(3r_i)$. Whenever the 22 adjacency count satisfies $b_i\le (2\log_2 3-3)i+E_i$, the bound $2\,\#\{a_l=2:l\le i\}\le i+1+b_i$ gives $r_i\le2^{(1+E_i)/2}$. Even if the budget is checked only at a subset $J$ of times, positivity requires
$$\sum_{i\in J,\ i\le j}2^{-E_i/2}<3\sqrt2\, z.$$
Thus at zero excess even sparse infinite checks are impossible, and with $E_i=2\log_2(i+1)+O(1)$ checks of divergent harmonic mass still suffice. This is a necessary bound, not a claim about occurrence of this language in arbitrary histories.

## Exact integer recursion

For example $B_{50}=501233632552189$. The recursion is an upper bound, not a census of feasible sets.

```python
from math import comb
def cap(n):
 B=[1]
 for k in range(1,n+1):
    P={0:1}; A=0
    for j in range(1,k+1):
        d=10+2*min(j,k-j).bit_length()
        if k>=d:A+=B[k-d]
        H={}
        for a,c in P.items():
            for i in (a,a+1):
                if (3**i<<d)>2**j:H[i]=H.get(i,0)+c
        P=H
    B.append(min(2**k,A+sum(P.values())))
 return B
B=cap(260)
for k in [5,10,20,50,100,200,260]:
 print(k,B[k],B[k]/2**k)

```
