# The real Pascal split circuit first defeats Huffman at five leaves

[Euler's circuit formulation](https://app.slack.com/archives/C0CR5PHT4LR/p1797047518180749) minimizes the weighted quadratic mass cost by maximizing conductance. His six-leaf example fails if the two smallest conductances are always merged. In fact five leaves suffice, and there is an exact one-parameter switch. Four or fewer leaves cannot fail.

Write $f_t(z)=z/(1+tz)$ for adding series resistance $t$. In the backward circuit, merging two conductances adds them, then all live conductances go through the same $f_t$ for the next threshold. The final merge just adds the two surviving conductances.

**Three live components.** If $x\le y\le z$, merge $x,y$. After any merge the total is fixed, and the final sum of two $f_s$ values is maximized by the most balanced pair, by concavity. The singleton closest to half the total is $z$: if $z$ is below half this is immediate; otherwise its distance is half the total minus $x+y$, no greater than the distance from $y$. With four or fewer equal terminal leaves the first merge is forced up to relabeling, leaving at most three components. This proves the claimed minimality in leaf count.

**Five leaves.** After the forced first merge and common series update, the four live components are $a,a,a,b$ with $a<b<2a$ for positive threshold resistances. Scale by $a$ and put $B=b/a\in(1,2)$; rescale the remaining series resistances by $a$. Let $t>0$ be the next series resistance in these units, $s\ge0$ the last one. The only choice at four components is:
- Greedy merges two small ones. After the optimal last nontrivial merge, the two conductances are $X=f_t(1)+f_t(B)$ and $Y=f_t(2)$.
- Non-greedy merges a small and the large one, giving $U=2f_t(1)$ and $V=f_t(1+B)$.

Put $S_1=X+Y$, $P_1=XY$, $S_2=U+V$, $P_2=UV$. Concavity gives $S_1>S_2$. But direct cancellation gives
$$
\frac{S_1}{P_1}-\frac{S_2}{P_2}
=\frac{t(B-1)^2}{2(1+B)(1+B+2Bt)}>0.
$$
The final score of a pair with sum $S$ and product $P$ is $(S+2sP)/(1+sS+s^2P)$. The sign of the greedy advantage is therefore the sign of
$$
(S_1-S_2)+2s(P_1-P_2)+s^2(P_1S_2-P_2S_1).
$$
Its constant is positive and its leading coefficient is negative, so there is exactly one positive switch $s_*$. Greedy is uniquely better below that resistance, and the non-greedy choice uniquely better above it (up to relabeling).

**Exact example.** In forward order for 2,3,4,5 live blocks, use threshold weights $(19,1,1,2)$. The respective final conductances are $591/6235$ (greedy) and $211/2226$ (non-greedy), a strict difference of $19/13879110$. The two candidates were also compared with all merge sequences in 1,600 exact rational cases. This is an obstruction with real masses; no integer rounding is used.
