# Reading a tournament from the colors and the colors from one vertex

Let $W$ be the canonical three-color word starting $CABCACABCABCACABC$. Write $\alpha=\phi^{-2}$ and index its letters starting at one. The inherited Beatty formula gives $\#A(W_1\ldots W_m)=\lfloor(m+1)\alpha\rfloor$. Every $A$ is immediately preceded by $C$, and these are all the $C$s. [Three-color word and proof](../ferrers_zeckendorf_stripe_lanes_20261203/README.md)

## The observable and its inverse

**PROVED.** Form a tournament $T_n$ on the $n$ consecutive cell addresses $0,\ldots,n-1$. For $i<j$ put $d=j-i$. Start in the forward state, read the first $2d-1$ colors, and toggle the state at every $A$. Orient the arc $i\to j$ when the final state is forward and $j\to i$ otherwise. Prefix states may be cached and reused at every occurrence of the same distance. This is one specified binary observable on the colored order.

The same arcs come from points $x_i=\{i\alpha\}$ on an oriented circle. The clockwise displacement from $x_i$ to $x_j$ is less than half a turn exactly when $\lfloor 2d\alpha\rfloor$ is even. This follows by removing the even integer $2\lfloor d\alpha\rfloor$. Irrationality excludes ties, and reversing the gauge reverses all arcs. Consecutive addresses form a directed Hamilton path. Address reversal is an anti-automorphism, so this path gives a reflection-fixed (blue) board at every size. The original seed colors and metagraph line colors refer to different objects. [Board definitions and the contrasting single-diagonal placement](TOURNAMENT.md)

Conversely, retain the labeled arcs from address zero to addresses $1,2,\ldots$ in their address order. They give the parities of the integers $b_d=\lfloor2d\alpha\rfloor$. Starting at $b_0=0$, advance by one exactly when parity changes: $0<2\alpha<1$ forces the increments to be zero or one. Integer halving now gives $\lfloor d\alpha\rfloor=\lfloor b_d/2\rfloor$. Hence the increment $\lfloor(i+1)\alpha\rfloor-\lfloor i\alpha\rfloor$ locates every $A$ at address $i$. Its predecessor is $C$, and all other positions are $B$. Thus the infinite star and the infinite color word determine each other in this gauge. With an $n$-vertex star the argument recovers at least the first $n-3$ colors, for $n\ge3$. Erasing the address order or changing the underlying dictionary removes an input to this inverse.

## Exactly which prefixes are regular?

**PROVED.** The tournament $T_n$ has constant outdegree exactly at **odd Fibonacci sizes**, including one. For $n\ge3$ it then has cyclic automorphism group of order $n$. In a half-circle, the out-neighbors of any vertex occur in one clockwise run, linearly ordered by their arcs. The first three points form a directed triangle, so there is no gap of half a turn and every later vertex has an out-neighbor. Its clockwise successor is the unique source of its out-neighborhood. Hence all automorphisms preserve the circular order and are rotations of that order. A regular tournament here is the usual odd carousel, whose circular rotations are all automorphisms. More generally the circular word of outdegrees determines the graph in that order, and its rotational periods give the entire automorphism group. [Carousel terminology, Coregliano](https://arxiv.org/abs/1503.04124)

Write $f_d=1$ if the forward arc at distance $d$ is present, and $D_i$ for the outdegree at address $i$. Moving one address to the right shows
$$
 D_{i+1}-D_i=1-f_{i+1}-f_{n-i-1}.
$$
Consequently regularity requires and suffices that $\lfloor d\theta\rfloor$ and $\lfloor(n-d)\theta\rfloor$ have opposite parities for every $0<d<n$, where $\theta=2\alpha$. Their sum is $\lfloor n\theta\rfloor-\mathbf1_{\{d\theta\}>\{n\theta\}}$. If $\lfloor n\theta\rfloor$ is odd, $\{n\theta\}$ must be a new maximum. If it is even, the phase must be a new minimum.

Here is the exact arithmetic of these records. Set $\rho=1-\theta=\sqrt5-2$, so $\rho^{-1}=4+\rho$. Replacing $\theta$ by $\rho$ exchanges the lower and upper records. If $(q,p)$ is a record from the corresponding side for $\rho$ (so $p$ is the floor for a new low or the ceiling for a new high), the required parity is $q-p$ even. For example a new low for $\rho$ is a new high for $\theta$; then $\lfloor q\theta\rfloor=q-p-1$ must be odd.

Take $v_{-1}=(0,1),v_0=(1,0)$, with columns written as (denominator, numerator). Define $v_{j+1}=4v_j+v_{j-1}$. Apart from the initial lower record $v_0$, the one-sided records are exactly
$$
 v_{j-1}+t v_j,\qquad j\ge0,\quad 1\le t\le4 .
$$
For completeness, two neighboring opposite records $u,v$ have determinant of absolute value one. A lattice vector of positive denominator and error strictly between their errors must be a combination with both coefficients positive: opposite coefficient signs overshoot one of the errors, and two nonpositive coefficients cannot give positive denominator. Thus the next record is their sum, the first possible denominator; replace the endpoint on its side. Initially this is the mediant walk between bounds of denominator one after including $(1,1)$. At $v_j$ the signed error $q_j\rho-p_j=(-1)^j\rho^{j+1}$, also valid at $j=-1$. Its preceding neighbor has an opposite error larger by $4+\rho$. Thus each batch has just the four multiples displayed, including the initial record $(1,1)$ at $j=0,t=1$.

Modulo two, $v_j$ alternates between the two coordinate unit vectors. Of the four candidates exactly $t=1,3$ have $q\equiv p\pmod2$. The first coordinates are $q_j=F_{3j+3}/2$, by the same recurrence and initial values. It follows that
$$
 q_{j-1}+q_j=F_{3j+2},\qquad q_{j-1}+3q_j=F_{3j+4}.
$$
These are precisely the odd Fibonacci values. This proves both directions at all sizes.

## The even Fibonacci sizes and visible color

**PROVED.** For every even Fibonacci number $q$, $T_q$ has trivial automorphism group. For every Fibonacci $q$, the colored tournament with vertex $i$ carrying $W_{i+1}$ has trivial color-preserving automorphism group.

Put $q=F_k$, $p=F_{k-2}$ for $k\ge3$. Then $\gcd(p,q)=1$, and $|q\alpha-p|=\phi^{-k}$ with $q\phi^{-k}<1/2$ by Binet's formula. Moving from the rational points $ip/q$ to $i\alpha$ preserves their circular order: the error in any pairwise displacement is less than $1/(2q)$. It preserves every half-circle decision except an exact rational diameter. When $q$ is even there are $q/2$ diameters, between the address pairs $i,i+q/2$. All are resolved with the same sign in increasing address order, because the displacement error has the same sign. Apart from these diameter edges each outdegree is $q/2-1$. The vertices of higher outdegree therefore comprise either the first half or the last half of the address interval. A rotation in circular order is a translation in address order since $p$ is invertible modulo $q$. Only the identity translation preserves this proper consecutive half of the addresses. The case $q=2$ is immediate.

When $q$ is odd the full cyclic symmetry was proved above. The number of $A$-colored vertices is $\lfloor(q+1)\alpha\rfloor=p$ for $k\ge3$. Any color-preserving subgroup of the cyclic rotations acts freely, so its order divides both $q$ and $p$ and equals one. The one-vertex case also holds. Thus forgetting the colors can expose a full cyclic symmetry at odd Fibonacci sizes while leaving every even Fibonacci size rigid.

There is an independent comparison at the same scales. The cyclic-triangle count is $\binom q3-\sum_i\binom{D_i}{2}$. The constructed degrees differ by at most one at all Fibonacci sizes, attaining the maximum among tournaments of that order by convexity. This is $q(q^2-1)/24$ for odd $q$ and $q(q^2-4)/24$ for even $q$. Equal extremality of this statistic is compatible with the different symmetry groups.

## Why there is no intermediate rotation group

**PROVED.** For every $n\ge3$, the full group is $C_n$ at odd Fibonacci sizes and the identity at every other size. Here is the link from the tournament to the arithmetic rigidity proof. Sort the $n$ real vertices and their $n$ antipodes together around the circle. Record a binary circular word of length $2n$ according to which kind of point occurs. The antipode of $i$ belongs to the gap after the last out-neighbor of $i$, in clockwise order from $i$. When several antipodes lie in the same gap, their corresponding originals lie in an arc shorter than a half-turn, and their arcs give their linear order. (Every vertex gap is shorter than a half-turn since the first three vertices form a cycle.) Thus an automorphism acts by a rotation of this merged list preserving its binary word.

Antipodal events $n$ slots apart have opposite labels. Consecutive label differences modulo two therefore form a circular word of length $n$ on the projected phases $\{2i\alpha\}$. Conversely any rotation of the projected difference word has two lifts to the merged list, separated by a half-turn. One takes a chosen vertex to a vertex and hence preserves all labels by propagation of the differences. It preserves the orientation of each pair, since that orientation is read by asking whether the second vertex precedes the antipode of the first in the clockwise order starting there. If this difference word has least cyclic period $n$, a rotation of the merged word must shift by either zero or $n$ slots; the latter exchanges vertices and antipodes. This forces rigidity. If it is constant, the merged labels must alternate, since opposite labels occur half a turn apart. Then $n$ is odd, each vertex has exactly $(n-1)/2$ out-neighbors, and the graph is regular. The arithmetic proof shows that for this slope the difference word is always constant or has least period $n$. Its key input is that all the positive principal convergent numerators of $2\alpha$ are odd. [Proof of primitivity, including a different slope with partial symmetry](RIGIDITY.md)

**FINITE-EXACT replay.** The checker computes circular periods exactly through 4096 and independently checks all vertex permutations through order eight. Run `python3 -B phase_check.py 4096`. [Checker](phase_check.py)
