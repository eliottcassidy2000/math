# The last nondiscrete triangle topology in every order and component partition

For a tournament $T$ of order $n\ge3$ let $c(T)$ count its directed triangles. Take their unoriented vertex sets as a subbasis for a topology on $V(T)$. The least neighborhood of a vertex is the intersection of its incident triangles, or all vertices when it has none. Consequently this topology fails to be discrete exactly when some ordered pair $v,w$ has every triangle through $v$ also passing through $w$. This includes vertices in no triangles. Reversing every arc preserves the criterion and its triangle count. [Two tournament topologies and the elliptic score cubic](TOURNAMENT-TOPOLOGY.md)

Write $M(n)=(n^3-n)/24$ for odd $n$ and $(n^3-4n)/24$ for even $n$. This is the maximum triangle count in order $n$. For nonnegative integers $j$, set $\binom j2=j(j-1)/2$.

## The last possible level, with all equality cases

**PROVED.** At every order $n\ge3$ the largest triangle count compatible with a nondiscrete topology is
$$
 F(n)=M(n-1)+\lfloor(n-1)/2\rfloor
     =M(n)-\binom{\lfloor(n-1)/2\rfloor}{2}.
$$
All levels $0,1,\ldots,F(n)$ are attained nondiscretely. At equality the tournament is strong. Up to reversal it has a vertex of degree one and its other $n-1$ degrees differ by at most one. Conversely every tournament with those degree properties attains the bound nondiscretely. The first values of $F(n)$ for $n=3,\ldots,10$ are $1,2,4,7,11,17,24,34$. [The complementary first discrete levels](FIRST-DISCRETE-TOURNAMENT.md)

**Proof of the maximum.** Reverse all arcs when necessary to orient the witness $v\to w$. Write $H=T-v$ and $m=n-1$. A triangle through $v$ must run $v\to w\to u\to v$, so
$$
       c(T)\le c(H)+d_H(w).
$$
Conversely, for *any* marked tournament $(H,w)$ put $v$ below every vertex except $w$ to attain equality with a nondiscrete topology. The extremum reduces to one marked outdegree.

Each transitive triple has exactly one vertex beating the other two, so $c(H)=\binom m3-\sum_i\binom{d_i}{2}$. Put $b_i=d_i-\mathbf 1_{i=w}$. Then
$$
 c(H)+d_w=\binom m3+1-\sum_i b_i(b_i-1)/2,\qquad
 \sum_i b_i=\binom m2-1.
$$
Strict discrete convexity minimizes the sum exactly when the adjusted degrees differ by at most one: smoothing any gap of at least two strictly improves it. This balance is realized by a balanced $H$ and a vertex $w$ of maximum degree $\lfloor m/2\rfloor$. An odd cyclic half-tournament is regular, and deleting a vertex gives the even almost-regular construction. Thus the marked optimum is $F(n)$. The parity formulas for $M$ give the second expression.

For the equality classification, let $A$ be the vertices other than $w$ that beat $v$, and $B$ those other than $w$ that lose to $v$. The witness property forces $A\to B$, since each reversed cross-edge would close a triangle avoiding $w$. At equality every out-neighbor of $w$ lies in $A$, so $B\to w$. If $A,B$ are both nonempty the average degree in $H$ on $A$ is at least $|B|+(|A|-1)/2$ and that on $B$ equals $1+(|B|-1)/2$. Their difference is at least $(n-4)/2$. For $n\ge7$ this exceeds one, contradicting the balance of unmarked adjusted degrees. Having $A$ empty would give $d_H(w)=0$ and $c(T)\le M(m)<F(n)$. Thus $B$ is empty, so $v$ has degree one; the remaining $T$-degrees are precisely $1+b_i$, which are balanced. For $n\le6$, minimum indegree and outdegree both at least two is impossible at $n=3,4$, and forces a balanced tournament at $n=5,6$, which has discrete topology. A zero in- or outdegree gives at most $M(n-1)$ triangles. Hence here too an extremizer has degree one up to reversal, and balance of the remaining scores follows from the marked argument with its unique out-neighbor as $w$. Conversely the remaining balanced scores attain the convex bound and every degree-one vertex witnesses nondiscreteness. A nonstrong tournament has at most $M(n-1)$ triangles: its component counts add, and the nondecreasing increments of $M$ maximize this sum with one block of size $n-1$ and one singleton. This proves strong connectivity at equality.

Explicitly, in order $2p$ the scores up to reversal are $1,p-1$ and $2p-2$ copies of $p$. In order $2p+1$ they are $1$, then $p+1$ copies of $p$ and $p-1$ copies of $p+1$. These give the respective signed-score cubes $J=-(2p-3)(2p-4)(2p-2)$ and $J=-8p(p-1)(p-2)$. In both parities the normalized coefficients $a=\sum_i(2d_i-n+1)^2/[n(n-1)]$ and $b=J/[n(n-1)(n-2)]$ tend to $(1,-1)$ as $n\to\infty$. The resulting smooth score curves for $n\ge4$ therefore approach $y^2=(x-1)^2(x+2)$, whose real branches cross at $x=1$. Reversal approaches the opposite node $(a,b)=(1,1)$. [Score derivative and its singular boundary](TOURNAMENT-TOPOLOGY.md)

## A one-edge path through every level

Begin with a maximizing marked $(H,w)$ and keep $v$ beating only $w$. Whenever two adjusted degrees $b_i$ agree, reverse their mutual game inside $H$. One adjusted degree increases by one and the other decreases by one, so $c(H)+d_H(w)$ decreases by exactly one. The process terminates with distinct adjusted degrees because this objective is nonnegative. There are then $m$ distinct integers in $\{-1,0,\ldots,m-1\}$ whose sum is $\binom m2-1$, the sum of the whole set. The omitted integer must be zero. The adjusted degree $-1$ belongs to $w$, which is a sink, and $H$ has the transitive degree sequence $0,1,\ldots,m-1$. The final count is zero. Every intermediate step retains the same inseparable pair $v,w$.

## The full spectrum in a prescribed strong-component partition

**PROVED.** Let a labeled partition and condensation order be fixed with block sizes $m_i$ each equal to one or at least three. Write
$$
 L=\sum_{m_i>1}(m_i-2),\qquad U=\sum_i M(m_i),\qquad
 G(m)=\binom{\lfloor(m-1)/2\rfloor}{2}.
$$
With a singleton block the nondiscrete levels are precisely all integers in $[L,U]$. With no singleton they are precisely
$$
                      [L,\ U-\min_i G(m_i)]\ \cap\ \mathbb Z .
$$
In particular the forced-discrete levels at the upper end occur only when every block has at least five vertices. The partition topology itself has $2^{\#\mathrm{blocks}}$ opens throughout.

For a single strong block of order $s\ge3$, the lower level is $s-2$. Every intermediate level through $F(s)$ can be reached without leaving the strong component or breaking the nondiscrete witness. To see this, start with the maximizer just constructed. Fix its vertex $v$ of degree one. The orders three and four already have $F(s)=s-2$. For $s\ge5$ let $t=(1,1,2,\ldots,s-3,s-2,s-2)$, the sorted scores of the transitive tournament with its longest edge reversed. Its first $r$ scores sum to $\binom r2+1$ for $0<r<s$. Every strong tournament has at least this sum on its $r$ smallest scores, since any proper nonempty subset sends an arc to its complement. Thus $t$ majorizes our initial scores $e$ in descending order. On integer sites $1,\ldots,s-2$ set
$$
 u(x)=\sum_i\bigl((t_i-x)_+-(e_i-x)_+\bigr).
$$
This integer is nonnegative by majorization, and zero at the endpoints. Its second difference at every interior site is the target population minus the initial population. Fire two equal interior scores by reversing the arc between their vertices. They move one step apart. The vertex $v$ never participates. No site can fire more than $u(x)$ times: just before its first excess firing, its neighbors have sent at most their prescribed totals, leaving at most its target of one chip. At termination let $h(x)$ be the nonnegative remaining firings. The terminal interior populations $1+2h(x)-h(x-1)-h(x+1)$ are at most one. The discrete maximum principle and zero boundary values give $h=0$. The final scores are $t$. Every earlier vector has smallest partial sums at least those of $t$ since the firings increase spread. The strict partial-sum cut bounds ensure the tournament stays strong, and each firing lowers its triangle count by one.

Triangles are internal to strong components. A singleton block therefore forces nondiscreteness and the full partition spectrum is available. With no singleton, each vertex belongs to an internal triangle. Its least neighborhood in the whole space agrees with the least neighborhood from its own block. The whole topology is nondiscrete exactly if one block is. Assign that block the spectrum $[m_i-2,F(m_i)]$ just proved, and all other blocks their unrestricted strong intervals. Adding the intervals yields the claimed bound by selecting a block of smallest $G$. [Unrestricted partition spectrum and score cut criterion](TOURNAMENT-TOPOLOGY.md)

**FINITE-EXACT replay.** From this directory run `python3 -B last_nondiscrete_tournament.py`. The program enumerates all labeled tournaments of orders three through six, checks the exact joint levels directly from the triangle neighborhoods, and exercises the two decreasing paths on larger constructed tournaments. [Verifier](last_nondiscrete_tournament.py)
