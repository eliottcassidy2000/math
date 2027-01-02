# A faster one-sided error for the Collatz endpoint product

This uses the [pinned definitions and comparison of consecutive depths](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L278-L318) and sharpens the **positive variation** estimate in the [product proof](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L427-L544). No analytic limit theorem about individual orbits is needed for the estimate.

Use $p,a,b,c,\Lambda,\gamma$ from the [prefix-capacity theorem](https://github.com/eliottcassidy2000/math/blob/4d893302d99fceb1443796512be0ac109ddca9b4/research/collatz-balanced-rank-all-prefix-capacity-and-sharp-logarithm.md). In particular $p=0.6090897679\ldots$, $\Lambda=3^p$, $a=\log(p/(1-p))$, $c=3/(2(a+\log 3))$, $\gamma=c\log 3$.

**Theorem.** Put $d=n+1$ and define
\[
 \lambda=3\,2^{-1/p}=0.9613731257\ldots,\qquad
 \nu=c(\log 2)/p=1.1069369361\ldots.
\]
Then
\[
 \sum_{m\ge n}(\log P_{m+1}-\log P_m)_+
 \ll \lambda^d (1+d)^{-\nu}.
\]
The source gives the explicit $4096(63/64)^d$; ours is asymptotic with an unspecified absolute constant. Neither bounds late decreases. In particular this is **not** a two-sided approximation to the limit or a proof that it equals $4/3$.

## Keeping the clock at which an old representative was missed

Use $S$ for the accelerated odd map, $U$ for positive odd numbers prime to three and $H_j(x)$ for the number of shortcut steps in $j$ returns. A depth-$j$ winner at $y$ maximizes
\[
 Q_j(x)=2^{H_j(x)}y/(3^j x)
\]
over $x\in U$ with $S^j x=y$. Write $M_j^*(y)$ for this maximum and $V_j=U\cap[1,6\cdot3^j)$. Let $X_j$ be the winning starts for targets in $V_j$, one per target. The product $P_n$ multiplies $M_d^*(y)/M_{d-1}^*(y)$ over $V_d$. As proved in the cited source, following a fixed winner from depth $d$ to $d+1$ can only decrease its ratio; deleting its first edge bounds the ratio by $1+1/(3x)$. Only incoming sources matter:
\[
 (\log P_{n+1}-\log P_n)_+
 \le \tfrac13\sum_{x\in X_{d+1}\setminus X_d}1/x .
\]

A new source wins also at $S^dx$ by prefix optimality. Hence $S^dx\notin V_d$, so $S^dx\ge6\cdot3^d$. For $H=H_d(x)$ the ordinary affine correction is at most $(3/2)^d-1$ (even steps shrink it). Consequently
\[
 6\cdot3^d \le 3^d x/2^H+(3/2)^d-1,
 \qquad x>5\cdot2^H .
\]
Thus on the shell $2^\ell\le x<2^{\ell+1}$ the first $\ell$ shortcut bits contain **at least $d$ ones**, not merely $\ell\ge d$. This extra mark changes the exponential rate.

## Counting new sources, shell by shell

At any prefix of $i$ shortcut bits with $j\le d$ ones there can be no smaller positive odd unit start reaching the same intermediate state with the same two counts. Otherwise following the same remaining path to $S^{d+1}x$ gives a strictly larger score at the same duration. Even if the intermediate state is even, the next odd return is unchanged. So there are at most $3\cdot3^j$ prefix words in that bin by the rank theorem.

Write $f(t)=pt-c\log(1+t)$ and let $L$ be the positive solution $f(L)=d$. For $\ell\le L$, convexity gives $f(i)\le d$ throughout $0\le i\le\ell$. Thus **all the negative-clearance bins** of the rank theorem are covered by the preceding argument, with capacity constant 3. No assumption is required on prefixes with more than $d$ ones. The terminal clearance is at least $u=d-f(\ell)\ge0$. By the theorem's tail estimate, using that distinct starts in the shell have different $\ell$-bit words, the reciprocal sum for that shell is
\[
 \ll 2^{-\ell}\Lambda^\ell(1+\ell)^{-\gamma}(1+u)e^{-au}
 = 3^d2^{-L}(1+u)\exp\big((L-\ell)\log 2-bu\big),
 \qquad b=a+\log 3 .
\]
Here $u=p(L-\ell)-c\log((1+L)/(1+\ell))$. Only $\ell\ge d$ contribute. On this range the log ratio is bounded, and
\[
 bp-\log2=-\log(2(1-p))>0.
\]
The sum over these shells is therefore $O(3^d2^{-L})$. For $\ell>L$ simply charge all $|V_{d+1}|=2\cdot3^{d+1}$ possible sources at weight at most $2^{-L}$ each. Finally
\[
 3^d2^{-L}=(3\,2^{-1/p})^d(1+L)^{-c\log2/p},
 \qquad L\asymp d.
\]
Summing over future depths proves the result.

## Two consequences

1. For the same $X_d$, any half-open interval of length $2^\ell$ contains $O(\Lambda^\ell/(1+\ell)^\gamma)$ sources, uniformly in $d$. If $f(\ell)\le d$ the negative-clearance argument applies without the terminal restriction. Otherwise the entire list has size $2\cdot3^d<2\cdot3^{f(\ell)}$. The same uniform bound holds for sources winning at every depth, directly by the prefix bound. Their series of $x^{-\log_2\Lambda}$ converges since $\gamma>1$.
2. With $b_n=(\log P_{n+1}-\log P_n)_+$ the critical sum $\sum_n b_n\lambda^{-n}$ converges since $\nu>1$ (indeed $\nu>\gamma$ since $\Lambda<2$). The weight here is at the exact boundary of the estimate. This controls upward changes only.
