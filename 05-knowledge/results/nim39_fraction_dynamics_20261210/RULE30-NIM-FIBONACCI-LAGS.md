# Three long lags recover every short difference

**PROVED.** For every fixed shift count $r+1$, two neighboring Fibonacci lags and one doubled lag recover **the entire row space** of the adjacent differences on a growing prefix. Every entry obeys the triangular restriction that the base date is smaller than the lag. The required scales may be as sparse as $n=2^j$, or sparser. This yields an exact center-only criterion for Problem 1 and unconditional full rank for two physical observations that retain more than the center. The transfer to the center alone remains **OPEN**.

The distinction from [gluing neighboring dyadic currents](RULE30-NIM-SEAMS.md) is that no data from an intervening scale are needed as lag columns in this test. For a non-dyadic lag its differences need not equal a single nonlinear block current. We give their exact physical implementation below.

## The finite rank identity

Use $F_1=F_2=1$ and $n\ge5$. Write
$$
 b=F_{n-2},\quad a=F_{n-1},\quad h=F_n=a+b,\quad q=F_{n+1}=h+a.
$$
The third lag is the Zeckendorf carry $2h=q+b$. In the [Ferrers rope convention](../zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) the two copies of the same width normalize to two nonadjacent widths. It matters that the **smaller** one is retained. It will act by addition modulo $a$.

Let $c$ be any word of bits or fixed-length binary vectors, $B_l(t)=c(t+l)+c(t)$ over $\mathbb F_2$, and
$$
  1\le r\le\min(b,a-b+1),\qquad N=2q-r .
$$
Use the following rows $(B_l(t+j))_{0\le j\le r}$, with one row for each coordinate for vector words.

| Lag $l$ | Starting dates $t$ |
|---|---|
| $h$ | $[0,h-r)$ |
| $q$ | $[0,q-r)$ |
| $2h$ | $[0,a)\ \cup\ [h-r,h-1)$ |

Call the stack $J_{n,r}$. Every date $t+j$ is less than $l$. Its row space is exactly that of
$$
           (B_1(t+j))_{0\le t<N-1,\ 0\le j\le r}.                  \tag{1}
$$
In particular these two matrices have identical right kernels and ranks. The stack uses precisely the dates of $c$ below $2q$ as its available interval. No assumption on independence of collisions is involved.

### Why the carry connects the pieces

Write $X_t=(c(t+j))_{0\le j\le r}$. An edge $t\longleftrightarrow t+l$ gives $X_t+X_{t+l}$. Adding along a path gives the difference of the endpoint rows. Thus any spanning tree on $0,\ldots,N-1$ supplies exactly the row space of the adjacent path. We prove the displayed edges form such a tree. Only $0<b<a$ and $\gcd(a,b)=1$ are needed besides the inequalities on $r$.

First take the $h$ and $q$ edges. On $[0,h)$ their components are the classes modulo $a$ on $[0,h-r)$, together with one separate vertex for each $x\in[h-r,h)$. Indeed each $h$ edge identifies $h+t$ with $t$ for $t<h-r$. The $q$ edges landing below $2h-r$ start at $t<b-r$ and so identify $t$ with $t+a$. All other $q$ edges attach successive new vertices from $2h-r$ through $N-1$, with first endpoints below $q\le2h-r$. This gives $a+r$ components.

Each $2h$ edge is equivalent after contraction to $t\longleftrightarrow t+b$, since $2h=q+b$. For $0\le t<a-r$ this joins classes $t$ and $t+b\bmod a$. For $a-r\le t<a$ it joins class $t$ to the separate vertex $x=t+b\in[h-r,h)$. Taking another $2h$ edge at $x$ joins this vertex to $x+b$, which the $h$ edge identifies with $x-a$. This is precisely the desired class $t+b\bmod a$. The last continuation at $x=h-1$ is omitted. Thus the resulting graph is the cycle of addition by $b$ modulo $a$, with $r$ edges subdivided once and one final segment removed. Coprimality gives one cycle. The chosen graph is connected and has $N-1$ edges, proving the claim.

### The exact width where connectivity fails

Even allowing **all** edges of these three lengths whose endpoints lie below $N$ and whose bases meet $t+r<l$, the same bound on $r$ is necessary for connectivity for $1\le r\le h$. If $r>b$, vertex $2h-r$ lies below $q$ and is isolated. For $r\le b$, additional $2h$ edges have $t<2a-r$. At $a\le t<h-r$ they join the same class to itself via $t-a$. At $h\le t<2a-r$ they duplicate the class edge from $t-h$ to $t-a$. The only useful continuations are those at $x\in[h-r,h)$ below $2a-r$. If $r>a-b+1$, at least two final segments of the subdivided cycle are missing, so the graph is disconnected. This is sharpness for the row-difference graph, not an impossibility theorem for recurrences using the overlapping coordinates of the $X_t$.

For example $n=8$ gives $(b,a,h,q)=(8,13,21,34)$ and $2h=42=34+8$. At $r=6$ the lengths $21,34,42$ give $15+28+18=61$ edges on 62 vertices. At $r=7$ even the full permitted graph disconnects.

## Consequences for the single seed

For **any** unbounded strictly increasing list of Fibonacci indices $n_j$, a word is nonperiodic in the sense of failing eventual periodicity iff for each fixed $r\ge1$ the matrices $J_{n_j,r}$ have rank $r+1$ at **every sufficiently large** $j$. Indeed a persistent nonzero relation on (1) gives a recurrence of order at most $r$ for $B_1$. Its product with $1+S$ gives a monic forward recurrence of order at most $r+1$ for $c$, where $S$ shifts by one date. Even a relation on infinitely many prefixes suffices, by the finite number of possible relations and the growing prefix lengths. Conversely a word with onset $T$ and period $p$ admits the common annihilator $S^T(1+S^p)$ on every difference.

There is a quantitative consequence on each individual triple of lags. If $J_{n,r}$ has deficient rank, take a relation with greatest index $d\le r$. It gives the order-$(d+1)$ recurrence on $c$ starting at each date $0,\ldots,N-2$. Extending by this recurrence agrees for at least $N+d$ dates. The vector-valued continuation has shift orbit in a binary space of dimension at most $d+1$, hence has onset and period $T,p$ with $T+p\le 2^{d+1}$. This dimension does not grow with the number of coordinates because they share the relation.

For the Rule 30 single seed write $a_t(x)$ for the site and $P_t(x)=a_t(x)a_t(x+1)$. At every allowed $n,r$, **each of the following sufficient inequalities forces rank $r+1$** for the indicated stack.

| Input word | Sufficient condition |
|---|---|
| $W_t=(a_t(0),(1-a_t(0))a_t(1))$ | $N>2\cdot2^{r+1}$ |
| $D_t=(P_t(-1),P_t(0),P_t(-2)+P_t(1))$ | $N>16\cdot2+140\cdot2^{r+1}$ |

The first uses the [left decoder](RULE30-NIM-SEAMS.md#proof-of-gluing), which bounds a periodic prefix by $2T+2p$. The second uses the [marked strip](RULE30-NIM-18.md#three-collision-bits-force-aperiodicity), which bounds it by $16\max(T,2)+140p\le32+140(T+p)$. Thus rank of order $\log_2 F_n$ is compulsory on these observations at **every** sufficiently large level, including $n=2^j$. Some one lag contributes at least a third of the rank.

For the center alone apply exactly the same stack. If a center period with onset $T$ and period $p$ exists, the visible neighbor must contribute rank at least $r+1-T-p$ on **each** first-row triple in the table. This is a necessary burden on that neighbor. The graph argument moves between lags without moving between spatial sites.

### Physical computation and what sparsity means

For the center use [the dyadic nonlinear current](RULE30-NIM-TABLE.md#the-physical-entries) at date $t-2^i$ to move from any nonzero address $t$ to $t-2^i$, where $i$ is the highest occupied position. Each move is inside the collision triangle. Taking the XOR of the two paths from $t$ and $t+l$ to zero gives $B_l(t)$ using at most $2\lceil\log_2(2q)\rceil$ physical current values per entry on this prefix. The same computation uses $[0,2q)$ as the time interval. Thus the three **tested lags** are long and sparse. Their implementation by dyadic currents may use smaller scales. It would be incorrect to drop the linear terms from a general non-dyadic Rule 30 block simply because $t<l$.

One can also choose a dyadic $h=2^i$ and an odd $a$ strictly between $h/2$ and $h$, setting $b=h-a$ and $q=h+a$. Then $a,b$ are coprime. The same graph proof applies and now both lags $h,2h$ are single pure currents row by row. Choosing the odd $a$ nearest to $2h/3$ keeps the allowable shift width at $h/3+O(1)$. With only dyadic lags at these scales, all edges preserve the residue modulo $h$, which explains why one non-dyadic bridge matters.

### If one permits dates outside the triangle

There is a two-lag variant for any coprime $1\le h<q$. Use the $h$ rows at $0\le t<q-1$ and $q$ rows at $0\le t<h-1$, allowing arbitrary shift width. The graph is now the cycle of addition by $h$ modulo $h+q$ with vertex $h+q-1$ deleted. Thus the same row identity (1) holds with $N=h+q-1$. The price for dropping the third lag is that some bases can exceed their lag. In contrast, merely using all permitted $h,q$ edges of the triangular test on $2q-r$ vertices leaves the $a+r$ components counted above.
