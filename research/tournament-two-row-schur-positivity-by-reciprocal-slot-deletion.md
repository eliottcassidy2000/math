# Two-row Schur positivity from a small feedback set

Let $T$ be a tournament on $n$ sites, $r$ its maximum number of disjoint directed triangles, and $s$ the size of any feedback vertex set (its complement is transitive). For $2\le j\le n/2$,

$$ n \ge (2j+4)s+r+2j-1 \quad\Longrightarrow\quad
[s_{(n-j,j)}]U_T\ \ge\ \binom nj-\binom n{j-1}>0. $$

Taking the union of a maximum triangle packing gives $s=3r$. In particular, **a negative first nonhook coefficient requires $n<25r+3$**. Packing two is therefore positive at all $n\ge53$, without any robustness hypothesis. These are sufficient bounds, not claimed sharp. The right side is attained on transitive tournaments.

## The exact marked sum

By [Grinberg and Stanley, Theorem 1.39](https://arxiv.org/pdf/2307.05569#page=14), specialization at $(1,x)$ gives
$$ U_T(1,x)=\sum_P 2^{|P|}(1+x)^{u(P)}\prod_{C\in P}(1+x^{|C|}), $$
where $P$ runs over unordered packs of directed odd cycles of length at least three and $u$ counts unused vertices. In two variables, shapes of more than two rows vanish and $s_{(n-i,i)}(1,x)=x^i+\cdots+x^{n-i}$. Thus extract $[x^j](1-x)U_T(1,x)$.

Mark a subpack $Q\subseteq P$ of total length $j-v$ with $0\le v\le j$. Its signed contribution after removing the weight $2^{|P|}$ is
$$c_v(u)=\binom uv-\binom u{v-1}.$$
Use zero outside the binomial range. At $v=0$ this is one. Otherwise the negative terms are confined to $v-1\le u\le 2v-2$. The entire loss is exactly
$$\sum_{u<2v} -c_v(u)=\binom{2v-1}v-\binom{2v-1}{v+1}
=c_v(2v)=\frac{\binom{2v}v}{v+1}\le c_v(2v+1).$$

## Delete two, at a price depending on the cycle

Fix $Q$, keep $P$ nonempty, and let $W_u$ be the sum of $2^{|P|}$ over packs containing $Q$ with $u$ unused sites. We prove $W_{u+2}\ge W_u$ for $0\le u\le 2v-1$. The transitive case is immediate, so suppose $s>0$.

Every cycle meets the feedback set $F$. A cycle with $b$ such contacts consists of the cyclically ordered contacts and $b$ possibly empty slots between them, each an increasing subsequence of the common transitive order. In each occupied slot protect its first and last site (only one if they agree). Everything else inside a slot is free. Removing two free sites in the same cycle, even from different slots, preserves all required arcs, oddness and the lower length bound three: the endpoint protections keep every occupied slot nonempty, and keep at least two sites when the slot originally had at least two.

Index the unmarked cycles by $i$, with $b_i$ contacts and $a_i$ free sites. Their number is at most $r$ since every directed cycle contains a triangle on its vertices. Put $A=\sum_i a_i$. At most $3s$ sites in the unmarked cycles are contacts or protected endpoints, so
$$ A\ge n-u-(j-v)-3s\ge n-2j+1-3s\ge (2j+1)s+r.$$
In particular there is an unmarked cycle. Count every possible pair removal in cycle $i$ with weight $2^{|P|}/b_i$. Relative to $2^{|P|}$, the outgoing weight is at least
$$ \sum_i\frac{\binom{a_i}2}{b_i}
\ge \frac{(\sum_i(a_i-1)_+)^2}{2\sum_i b_i}
\ge\frac{(A-r)^2}{2s}. $$
The first bound uses weighted Cauchy. At a given resulting pack choose the two removed sites from its $u+2$ unused sites. In cycle $i$ they have at most $b_i^2$ slot assignments, each with at most one insertion order because the chain order is fixed. Neither the number of cycles nor $b_i$ changes. Hence the incoming weight divided by the pack weight is at most
$$ \binom{u+2}2\sum_i b_i\le \binom{u+2}2s.$$
It follows that $W_{u+2}\ge W_u$ since $(A-r)^2\ge s^2(u+2)(u+1)$. The reciprocal contact weight is what avoids an extra factor equal to the number of cycles.

Each negative even layer now has weight at most $W_{2v}$ and each negative odd layer at most $W_{2v+1}$. The Catalan identity pays for **each parity separately** using these two nonnegative layers. Thus every fixed $Q$ has nonnegative net contribution from nonempty packs. The empty pack gives exactly the displayed lower bound.

## Checks and limitation

For $j=2$ the contribution is $u(u-3)/2$ per unit of pack weight. Take the four-site directed cycle with chords $0\to2,1\to3$. The empty pack gives 2, its two triangles give $-2$ each, and there are no other packs, so the answer is $-2$. One cannot simply assert positivity because the complement of a triangle is transitive. The proof needs room inside the slots. It says nothing about all shapes or all tournaments with packing of linear size.
