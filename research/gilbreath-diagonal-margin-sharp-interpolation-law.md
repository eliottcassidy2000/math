# Quantitative deletion-universal positivity: the second arm has a separate budget

For an increasing integer list, take any sublist first, form its gap row, and stack successive adjacent absolute differences, aligned on the left. Require all cells positive and every fully present minor to be at least $\delta$ times its main diagonal product. Let $F(W,\delta)$ denote the largest number of original sites with this property and with span at most $W$ times the minimum original gap. All logarithms here are base two.

**Theorem.** For $0<\delta\le1/2$ put $L=\log\log W,\ H=\log\log(1/\delta)$. Uniformly as $W$ grows,
$$F(W,\delta)=L+\min(L,H)+O(\log(L+2)).$$
For any fixed $\delta$ in that range the sharper estimate is $L+O_\delta(1)$. Thus $\delta=2^{-(\log W)^\beta}$ for fixed $0\le\beta\le1$ gives leading constant $1+\beta$. In particular the half-diagonal requirement from the [prime-gap construction](https://github.com/eliottcassidy2000/math/blob/719f9df24357a5de3561aef4db13038497a97e81/research/gilbreath-growing-total-positivity-and-smith-lists-shrinking-boxes.md) really does change the leading constant from two to one.

## Upper bound

Use [the two-level argument](https://github.com/eliottcassidy2000/math/blob/970f3e4081b06be71925814a95da4f9d1d22a36d/research/gilbreath-sharp-two-slot-all-depth-folded-gap-minors.md). After scaling the first gap to 1, let $j$ be the first index ending a triple with second gap at least twice the first, or the list length if absent. At most $1+L$ sites lie at or after $j$, and $j\le13+L$. Before the turn let $T_i=x_{j-1}-x_i$. That proof gives $3T_8<1/2$ and $3T_{i+1}<(3T_i)^2$ for $8\le i\le j-5$.

For any such $i$ take the four indices $0,i,i+1,i+2$ and gaps $u,v,w$. The quantitative minor reads
$$1-v/u\le(1-\delta)|w/v-1|<1-\delta,$$
since $u\ge1$, $v\le T_i<1$, and $0<w<2v$. Consequently $\delta<T_i$. At $i=j-5$ this gives $\delta<2^{-2^{j-13}}$ when $j\ge13$, so $j\le13+H$ too. The two budgets are separate.

## Fixed margin: one base works for arbitrary order

Take $x_i=16^{2^i}$ for $0\le i\le r$. On any selected list $y_0,\ldots,y_s$ the ordinary difference $\Delta^t y_j$ differs relatively from $y_{j+t}$ by at most $2^t16^{-2^{t-1}}\le1/8$ for $t\ge1$. This follows by expanding the binomial and using $y_{k-1}\le\sqrt{y_k}$. Thus all ordinary differences are positive and are the actual folded rows.

In a minor, order the row difference orders $t_i$ and column indices $j_i$ increasingly from $i=0$ (so $t_i\ge i+1$). For the leading array $y_{j+t}$ the base-16 log is $b_{j+t}$ where $b_k$ is a strictly increasing subsequence of $1,2,4,\dots$. Its second differences satisfy $\Delta^2 b_k\ge 2^k$. Hence each inverted permutation pair can be sorted with a positive increase in log product. For a nonidentity permutation let $k\ge1$ be its largest moved index. First sort the pair consisting of row $k$ and the row receiving column $k$. The rectangle of second differences includes the corner at $(t_k-1,j_k-1)$, so this one move gains at least $2^{2k-1}$. Rows beyond $k$ were fixed and cancel. The sum of all nondiagonal product magnitudes relative to the actual diagonal is bounded by
$$\sum_{k\ge1}(k+1)!(9/7)^{k+1}16^{-2^{2k-1}}<1/2.$$
Indeed the first term is below $1/64$, and successive ratios are $(k+2)(9/7)16^{-3\cdot2^{2k-1}}<1/2$. This proves the half-diagonal property simultaneously at all sizes and orders, without growing the base. Since the span ratio is at most $16^{2^r}$ this gives $F\ge L-O(1)$.

## Moving margin: two arms of unequal lengths

Use the [all-order Pascal and Hankel construction](https://github.com/eliottcassidy2000/math/blob/8a82b3cb5ef356e8609d6cb0adf4ef36b3c0b624/research/gilbreath-deletion-universal-total-positivity-sharp-leading-constant.md) with $l$ falling gaps and $r$ rising gaps, both positive. Set
$$ n=l+r+1,\quad B=2^{10n^2},\quad E=(n+1)2^{l+1}+2^{r-1}.$$
Use gaps $B^{1-2^{i+1}}$ for $0\le i<l$ followed by $B^{-E+2^i}$ for $0\le i<r$ and clear the denominator by $B^E$.

Here are the degree comparisons that make the unequal-arm variant quantitative. A sublist gap has as tag its largest constituent power. Falling tags dominate all rising tags. In every subsequent row each cell retains the largest tag of its interval; successive tags differ by at least a factor $B$ and the relative errors are below $2n/B$ as in the linked proof. A minor with $h$ falling and $k$ rising columns must use at least $k$ rising monomials. Terms with more have degree at most $-(k+1)(E-2^{r-1})<-kE-h2^l$. With exactly $k$ such factors the falling block has the Pascal expansion from the linked proof: the first $h$ shifts give a positive leading coefficient by strict anti-diagonal dominance and cancellation of the reversal sign. Its leading degree is independent of the chosen rows and at least $-h2^l$. Thus the rising block uses the last $k$ rows in diagonal order by strict convexity. Its leading degree $D$ is exactly the rising part of the main diagonal degree. The whole minor has leading coefficient at least 1 and degree at least $D-h2^l$. Its coefficient norm is bounded by $n!(2n\,2^n)^n<B/2$, so its value is at least $B^{D-h2^l}/2$. The diagonal product is at most $2^n B^D$ since every falling exponent is negative.

It therefore suffices that
$$ 10n^2 E\le \log W,\qquad n+1+10n^3\,2^l\le \log(1/\delta). $$
Take $r=\lfloor L-6\log(L+2)\rfloor$, $l=\lfloor\min(L,H)-6\log(L+2)\rfloor$. When $l\ge1$ both inequalities hold for all sufficiently large $L$ because $n\le 2L+1$. Otherwise the fixed-margin construction already gives the stated error. No claim is made that the secondary logarithmic loss is sharp.

This is a span theorem for a deletion-universal offset design, not a restriction on what occurs among the primes themselves. The quantitative obstruction already uses a single order-two margin on top of strict two-level positivity.
