# Every eligible Collatz target admits exponentially many balanced crossings

The [sharp adjacent-shell maximum](https://github.com/eliottcassidy2000/math/commit/02359b6a54c839fded8861a892eaf778cdd1e3cc) is attained at very special low targets. Existence of **some** crossing is instead widespread. The argument is about the marked inverse tree of the shortcut $T(x)=x/2$ for even $x$, $(3x+1)/2$ for odd $x$. It requires no assumption on eventual orbit behaviour.

Call a pair of distinct positive starts balanced at time $m$ if the first $m$ shortcut steps have equal odd counts and equal endpoints. Require the starts to be in adjacent shells $[2^{h-1},2^h)$ and $[2^h,2^{h+1})$.

**Theorem.** For any fixed positive integer $y$:

1. Such a pair with endpoint $y$ exists iff $3\nmid y$.
2. Such a pair with **first equal-time meeting** at $y$ exists iff $y\equiv2,8\bmod9$.
3. When $3\nmid y$ the least possible delay between the first meeting and the specified endpoint is
$$d(y)=\min\{d\ge0:2^d y\equiv 2,8\pmod9\}.$$
For residues $1,2,4,5,7,8$ this is $1,0,1,2,3,0$ respectively.
4. At **every sufficiently large clock** $m$ there are at least
$$c_y\,\beta^{2m}/\sqrt m$$
distinct pairs attaining that delay, where $c_y>0$ and $\beta>1$ solves $\beta^7=\beta^2+\beta+1$ ($\beta^2=1.4477288\ldots$). The clock threshold and multiplicative constant are not uniform in $y$.

## Necessity

A meeting at a multiple of 3 can only be pulled back by doubling at each step, so no distinct pair can lead there. At the first meeting the prefix odd counts still agree, since all subsequent letters coincide. A first meeting needs the even predecessor $2y$ and an odd one $(2y-1)/3$, so $y\equiv2\bmod3$. If $y\equiv5\bmod9$, this odd predecessor is divisible by 3. Its whole earlier history consists of doublings backwards, leaving just one odd letter on each branch. This is impossible across shells by the linked proof. Directly, for one odd letter, origins divided by $2^m$ at a unit target $r$ are $(r-2^{-j})/3$, $j\ge1$, with $2^{-j}\equiv r\bmod3$. At $r=1$ they lie in $[1/4,1/3)$, at 2 in $[1/2,2/3)$, and at $r\ge4$ in the open interval between two consecutive integers $\lfloor r/3\rfloor$ and $\lfloor r/3\rfloor+1$. None straddles a dyadic boundary.

For the delay claim pull back from $y$. Until the first target of residue 2 or 8 mod 9, every backward step on the common tail must double: an odd inverse is either impossible or would lead to a multiple of 3 with no branching anywhere upstream. This proves the lower bound.

## Two branches with a uniform separation

Use first a target $Y\equiv2,8\bmod9$. A block of length $j$ backwards takes a unit $v$ to $(2^jv-1)/3$. Require $2^jv\equiv4,7\bmod9$, so every new target stays a unit. There are precisely two choices in any six consecutive positive lengths. For $q$ such blocks followed by enough inverse doublings to use exactly $M$ steps, the source is
$$
 2^M(Y-c)/3^q,\qquad
 c=2^{-j_1}+3\,2^{-j_1-j_2}+\cdots+3^{q-1}2^{-j_1-\cdots-j_q}.
$$
Any suffix with lengths at least 2 has its own correction at most $\sum_{i\ge1}3^{i-1}/4^i=1$.

* Lower source: take $j_1=1$, then any allowed $j_2$ in $[5,10]$. Subsequent lengths are at least 2. Thus $1/2\le c\le(1+3/8)/2=11/16$.
* Upper source: take any allowed $j_1$ in $[6,11]$, then any allowed $j_2$ in $[2,7]$, and subsequent lengths at least 2. Hence $0<c\le1/16$.

The final forward sources have opposite parity, so the first equal-time meeting is at $M$. For every sufficiently large $q$ for which some integer $b$ satisfies
$$Y-1/4<3^q/2^b<Y-1/8,\tag{*}$$
the sources lie on opposite sides of $2^{M-b}$ and in adjacent shells: $Y-11/16>(Y-1/8)/2$ and $Y<2(Y-1/4)$ since $Y\ge2$. Their gap is at least $(7/16)2^M/3^q$. Here we take $M>b$, as is automatic below. Condition (*) is an irrational rotation test on $q\log_2 3$, and has density $\log_2((Y-1/8)/(Y-1/4))>0$ even on moving intervals of lengths tending to infinity. Indeed every nonconstant integer Fourier mode has geometric sums bounded independently of the initial index; approximate interval indicators from above and below. Irrationality follows from unique factorization of powers of 2 and 3.

## Count literal paths, not nominal block choices

Freeze the first two allowed lengths on each side as above, at total cost at most 18 per side. For a unit $v=1,2,4,5,7,8\bmod9$ the pair of available lengths in $[2,7]$ is, respectively,
$$
 (2,4),(3,7),(2,6),(3,5),(4,6),(5,7).
$$
Thus the $i$th shortest available length at every subsequent step is bounded by the $i$th member of the list
$$5,7,11,13,17,19,\ldots\quad(5+6j,\ 7+6j,\ j\ge0).$$
Choose an abstract list word and take its literal ranked choices sequentially. Different words give different inverse histories since the first differing rank at the same target selects different lengths. Padding to length $M$ by doubling is harmless: forward determinism recovers the full parity address from the start, and the positions of the odd letters recover all lengths.

The positive root above is characterized by $\sum_l\beta^{-l}=1$ over the list. Give letter $l$ probability $\beta^{-l}$. Its mean is $\mu=5+2/(1+\beta^2)+6/(\beta^6-1)$. Let $s=q-2$ satisfy $|s-M/\mu|\le\sqrt M$, and set $L$ to whichever of $M-18,M-19$ has parity $s$. The number of list words of $s$ letters with sum exactly $L$ is at least a constant times $\beta^M/\sqrt M$.

For detail, a letter is $5+2B+6J$, with independent Bernoulli $B$ of parameter $p=1/(1+\beta^2)$ and geometric $J$ of probabilities $(1-u)u^j$, $u=\beta^{-6}$. In $s$ draws, each total $a$ of the bits within $\sqrt{s}$ of $sp$ and congruent to $(L-5s)/2\bmod3$ gives an integer total $j=(L-5s-2a)/6=su/(1-u)+O(\sqrt{s})$. There are $\gg\sqrt{s}$ such choices. By Stirling's formula each of
$$
 \binom{s}a p^a(1-p)^{s-a},\qquad
 \binom{j+s-1}j(1-u)^s u^j
$$
is $\gg s^{-1/2}$ uniformly in these central windows (the linear Taylor term of the exponential rate vanishes at its mean, the quadratic term is bounded). Thus probability of total $L$ is $\gg s^{-1/2}$, and each word has mass $\beta^{-L}$.

Now (*) supplies $\gg_Y\sqrt M$ different $q$ in this window, with $b=q\log_2 3+O_Y(1)<M$. Pair the two independent lists of starts for each $q$. The odd count separates different $q$; hence at least $\gg_Y\beta^{2M}/\sqrt M$ distinct pairs. Finally set $Y=2^{d(y)}y$, $M=m-d(y)$ and append the shared $d(y)$ halvings to both paths. This proves all four assertions.

**Scope.** The proof constructs incoming paths for a specified target. It does not put that target in the basin of 1, give positive density among all starts, or transfer an average over residue classes to an individual outgoing orbit.
