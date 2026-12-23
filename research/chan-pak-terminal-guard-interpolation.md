# Seventeen terminal readings and a programmable guard

**PROVED.** Two-apex terminals under the same free four-letter word have a constant difference precisely when sixteen integer readings agree. A seventeenth gives the gain. A nonempty common transitive guard between the free word and the terminals reduces the test to twelve equalities and one gain. Only its **last** letter matters. The two linear ranks are exactly 17 and 13, including the gain.

With a nontransitive guard two discarded cubic readings can be programmed independently. In particular **every multiple of six** is a constant difference over all four-letter words at one site per letter, using $O(\log(2+|m|))$ extra vertices for gain $6m$. The particular seven-vertex seed has both heights divisible by three under every left extension. This does not divide into a construction of gain two.

## Path readings

Use the [two-apex terminal convention](chan-pak-two-apex-terminal-responses.md). All ordinary vertices of the free word beat the terminal $D$. Each letter gives twice the first apex's win bit plus the second's. Write $A,B$ for the two **loss** masks on $D$, the sites beating the respective apex. Index the apices by their names $i,j$ even if the masks agree. Let $e_{ij}$ be the indicator of the arc from apex $i$ to apex $j$.

Work in the [path algebra](chan-pak-paley-nineteen-gain.md#path-algebra-over-sets) over the integers. The variable of each vertex squares to zero. Brackets extract the coefficient of the product of all ordinary variables in $D$. Each path contributes its vertex product. Let $U$ sum all paths including the empty one. Let $V_i,W_i$ sum paths starting and ending, respectively, in mask $i$. Let $Y_{ij}$ sum paths starting in $i$ and ending in $j$. These endpoint conditions exclude the empty path. Set $Z_{ij}=Y_{ij}-e_{ij}$. Use these readings:
$$
\begin{aligned}
 h&=[U], & R&=[W_AW_BU],\\
 v_i&=[V_i], & w_i&=[W_iU],\\
 r_{ii}&=[W_i V_i], & r_{ij}&=[W_i V_j],\\
 z_{ij}&=[Z_{ij}U], & q_{ij}&=[Z_{ij}V_j],\\
 S_{ij}&=[W_i Z_{ij}U+W_iW_jV_i],\\
 T&=[W_A Z_{AB}V_B+W_B Z_{BA}V_A].
\end{aligned}                                                     \tag{1}
$$
Take both orders $ij=AB,BA$, counting $h,R,T$ only once. This gives $2+2\cdot7+1=17$ integers. The highest contact degrees of $q,S,T$ are three, three and four, respectively.

For two terminal choices take differences denoted by $\Delta$. Then at any fixed width $n\ge4$, including the case of prefix $33$ followed by $n\ge3$ free letters, the gain is constant if and only if **all readings except $T$ agree**. The constant is $\Delta T$. This criterion also gives the same gain at every shorter width. With an arbitrary marked left tournament $X$ replacing the free chain, the difference becomes $H(X)\Delta T$.

**Proof.** Use the [twenty-dimensional row space](chan-pak-two-apex-terminal-responses.md#the-twenty-independent-coordinates). In order $ij$ the state records $m$ for acceptance at the first gap, $s=0,1,2$ for failure, acceptance or emptiness of the middle gap, and $p$ for whether the last gap has begun. Put $\ell=1-p$, $d=[s=1]$, $f=[s=2]$. The terminal column is
$$
         [(m+W_i)(d+W_j-fZ_{ij})(U-\ell V_j)].                    \tag{2}
$$
Indeed when the middle gap has not begun, a nonempty extension must start outside $i$ and end in $j$. Keeping it empty requires $e_{ij}=1$. When the last gap has not begun, its nonempty extension must start outside $j$.

The relations on the row space are equal totals for the two orders, equal mass at $f\ell=1$, and equality of the mass at $f=1,\ell=0$ in either order with that at $f=0,\ell=1$ in the opposite order. A constant column difference on this space is a multiple of the $f\ell=1$ mass in one order. That mass is one for a chain. Thus differences between states changing only $m$, or only $s=0$ to $s=1$, vanish for this column difference.

* The coefficient of $m$ in (2) is
  $d(h-\ell v_j)+w_j-\ell r_{jj}-f(z_{ij}-\ell q_{ij})$.
  Varying $s,\ell$ reads all six terms separately. They must agree.
* Switching $s=0$ to $s=1$ at $m=0$ reads $w_i-\ell r_{ij}$, forcing equality of the remaining $r$'s.
* At $m=d=f=\ell=0$ the value is $R$. A unit in that state in each order is a row-space vector with zero $f\ell$ mass, forcing equality of $R$.
* At $m=d=0$, pair a unit at $(f,\ell)=(1,0)$ and one at $(0,1)$ in the opposite order. The sum is $2R-S_{ij}$, forcing the last equalities.

Conversely the terms of (2) left beyond those involving $h,R,v,w,r,z,q$ are
$$
 -f[W_i Z_{ij}U]-\ell[W_iW_j V_j]+f\ell[W_i Z_{ij}V_j].
$$
The mass at $f=1$ equals that at $\ell=1$ in the opposite order, so the first two terms combine to multiples of $-S_{ij}$. The last contributes $T$ times the common $f\ell$ mass. This proves sufficiency and also proves that **every** height is an integer linear combination of (1). For arbitrary $X$ the same relations hold by interchanging the two marked slots, and the common mass is the path count of $X$.

## A single guard removes four equations

Put a single ordinary vertex before $D$, after the free chain. For ordered pair $ij$ write $a,b$ for its loss bits at $i,j$, respectively. In formulas with both orders the bits travel with the names. Let $a_A,a_B$ denote the bits in order $AB$.

The guarded criterion is equality of the following twelve readings on the original terminals:
$$
 h,\ R,\quad
 w_i,\ z_{ij},\ r_{ii}+a v_i,\ r_{ij}+a v_j,\ S_{ij}-ab v_i
                  \qquad(ij=AB,BA).                             \tag{3}
$$
The guarded gain is
$$
                  \Delta(T+a_A q_{AB}+a_B q_{BA}).              \tag{4}
$$

For the guard variable $x$ the substitution is
$$
 U'=(1+x)U,\quad W_i'=(1+x)W_i+ax,\quad
 V_i'=V_i+axU,\quad Z_{ij}'=Z_{ij}+axW_j+abx .
$$
Expanding (1) yields
$$
\begin{aligned}
 h'&=h,& w'_i&=2w_i+ah,&v'_i&=ah,\\
 R'&=3R+aw_j+bw_i,&
 z'_{ij}&=z_{ij}+aw_j+abh,\\
 r'_{ij}&=r_{ij}+av_j+bw_i,&
 r'_{ii}&=r_{ii}+av_i+aw_i,\\
 q'_{ij}&=bz_{ij}+ar_{jj}+abv_j,\\
 S'_{ij}&=2S_{ij}+az_{ij}+2aR+abw_i+ar_{ji}+br_{ii},\\
 T'&=T+a_Aq_{AB}+a_Bq_{BA}+a_Aa_B(r_{AB}+r_{BA})+a_B S_{AB}+a_A S_{BA}.
\end{aligned}
$$
After matching $h,R,w,z,r'$ the equations for $q'$ hold automatically. The change in $S'_{ij}$ becomes $2\Delta(S_{ij}-ab v_i)$. Under (3) the extra terms in the last line cancel in differences, proving (4).

If a second letter is placed before this one, (3) applied to primed readings requires matching $h',R',w',z'$. Since $v'_i=ah'$ with a fixed bit, the remaining requirements reduce to matching $r',S'$. They force matching $q'$ as above. Thus this is **equivalent** to the test after just the inner letter and the gain is unchanged. Induction applies to any number of common outer letters. This explains the last-letter rule without relying on rank stability.

**FINITE-EXACT.** Modulo 101 the 64 transitive terminals with three sites span rank 17 for (1) and rank 13 after each fixed guard substitution. By the criterion, zero response at every four-letter probe forces zero readings, with the same argument for linear combinations. These finite ranks certify sharpness of the rational upper bounds.

## Interpolating the two cubic readings

**PROVED.** If constant gain occurs for any **two distinct** single-letter guards, it occurs for all four. Indeed some loss bit $a$ changes. Subtracting (3) for that bit shows $\Delta v_i=\Delta v_j=0$. Thus the original terminals match in all readings except possibly $q_{AB},q_{BA},T$.

Under that matching condition insert **any nonempty** common guard tournament $G$ with arbitrary contacts, all free sites beating it and it beating all terminal sites. Put $\beta_i$ equal to the number of paths spanning $G$ and ending at a loss of $i$. The gain over the free chain is
$$
           H(G)\Delta T+\beta_A\Delta q_{AB}+\beta_B\Delta q_{BA}. \tag{5}
$$
To prove this, consider (2) at the cut just before the terminal. The differences beyond the constant term are $mf\ell\Delta q_{ij}$. Here both later slots are empty, so all of the chain and $G$ traverse the initial slot. The number accepted at its end is exactly $\beta_i$, and the total is $H(G)$. This gives (5). No independence assumption on the two tag masks of $G$ is needed.

Use as $G$ a chain $1,\ldots,k$ with $k\ge2$, plus $x$ beating just 1. The counts ending at $x$ and at 1 are one each. The count ending at $j\ge2$ is $2^{j-2}$: after $x$ take 1, any subset of $2,\ldots,j-1$, then $j$. The remaining chain sites go before $x$. Thus $H(G)=2^{k-1}+1$ and the two $\beta$'s can be selected independently anywhere from zero to $H(G)$ by their binary expansions with two additional units. If $\Delta T=0$ and the two cubic differences have opposite signs, every multiple of their gcd is realizable. Take a Bézout solution, add a positive kernel vector until both coefficients are nonnegative, then choose the width. In particular gcd two in such a pair would suffice for a universal successor.

**A rational variation.** Allow the terminals to disagree on $v$ too, and require that the second apex beats all of $G$. Put $\theta=\beta_A/H(G)$. Then (3) remains the exact criterion with $a_A=\theta,a_B=0$, and the gain is $H(G)\Delta T+\beta_A\Delta q_{AB}$. The nonintegral $\theta$ can provide a test beyond all four discrete guards.

To see this, put bars on path sums for $G$. The substitution is now
$$
 U'=\bar U U,\quad W'_i=\bar W_i+\bar U W_i,\quad
 V'_i=\bar V_i U+V_i,\quad Z'_{ij}=Z_{ij}+\bar V_i W_j ,
$$
since every $\bar Y_{ij}$ with $i\ne j$ vanishes. Coefficient extraction first forces matching $h,w_i,R,z_{ij}$ in that order, with respective diagonal multipliers $H(G),[\bar U^2],[\bar U^3],H(G)$, all positive. Here brackets on barred expressions use all vertices of $G$. For the other readings write $g=H(G)$. After these first equalities, expansion gives
$$
 \Delta v'_i=0,\qquad \Delta r'_{ij}=g\Delta r_{ij}+\beta_i\Delta v_j
$$
also for $i=j$. The $q'$ differences now vanish once the $r'$ differences do, since $\Delta q'_{ij}=[\bar V_i]\Delta r_{jj}$ and $\beta_B=[\bar V_B]=0$. Next
$$
 \Delta S'_{ij}=[\bar U^2]\Delta S_{ij}
       +[\bar W_i\bar U]\Delta r_{ji}+[\bar W_j\bar U]\Delta r_{ii}.
$$
The last two terms vanish under the $r'$ equalities. In $\Delta T'$ the terms beyond $g\Delta T+\beta_A\Delta q_{AB}$ are $[\bar W_A\bar V_A]\Delta r_{BB}$ and $[\bar U\bar V_A]\Delta S_{BA}$, also zero. This proves the variation.

## All multiples of six and a permanent obstruction

**FINITE-EXACT seed, all-width proof.** Take the ordinary outneighbor masks $(104,81,35,70,13,26,52)$, numbered from zero, with the first apex beating the second. Change the two identical **loss** masks from $(92,92)$ to $(113,113)$. The first readings are
$$
 (h,R,T)=(189,2376,324).
$$

| $ij$ | $v_i$ | $w_i$ | $r_{ii}$ | $r_{ij}$ | $z_{ij}$ | $q_{ij}$ | $S_{ij}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $AB$ | 108 | 1044 | 468 | 468 | 423 | 129 | 1137 |
| $BA$ | 108 | 1044 | 468 | 468 | 612 | 237 | 2181 |

Only the two $q$ entries change, each increasing by six. The unguarded difference is not constant, as the sixteen-equation test shows. The four single-letter gains in ordinary win-letter order $0,1,2,3$ are $12,6,6,0$. This recovers the scale of the [guarded prefix](chan-pak-two-apex-prefix-transport.md) and explains the discrepancy through two cubic readings. By (5), setting $\beta_A=m,\beta_B=0$ gives gain $6m$ for every nonnegative $m$, using the logarithmic-size guard above. Swapping terminals gives negative gains.

Every input letter of the free chain remains independent. With guards $33$ and $00$ enclosing that chain the height grows as $\Theta_m(3^n)$ at fixed $m$. Assign the first guards to start the middle and last slots and the final guards to end the first and middle. The remaining fixed blocks can traverse the last slot in ordinary block order. Each free site has three slot choices. Conversely the fixed vertices contribute at most a constant factor to this assignment bound.

All entries in the table, including $h,R,T$, are multiples of three on both boards. The integral response formula proves that **all** heights remain divisible by three under every marked left extension, even if the left extension includes a different guard. This is a barrier to using these heights directly for the missing primes. Dividing the readings by three need not produce realizable terminals.

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_terminal_guard_interpolation.py`. The [checker](../04-computation/experiments/chan_pak_terminal_guard_interpolation.py) uses path counts indexed by subset and both endpoints. It verifies the finite ranks, the guard formulas for all transitive inputs through width four, the two complete seven-vertex readings, and selected programmed guards at orders three through five by adjacency DP and signature comparison.
