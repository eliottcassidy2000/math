# The two local errors left after canceling ternary and binary growth

**PROVED.** Give two apices completely independent contacts across a common cut. For a fixed pair of terminal responses, an exact gain of two on many inputs has to take a very special form. Either the gain is universal or almost every possible success is ruled out by one of three estimates. The last estimate is sharp, witnessed by the [signed-area trade](chan-pak-eight-vertex-area.md). The other local direction gives a **second eight-vertex trade**, controlled by simultaneous Nim flips.

## The second construction

Use either of two ordinary prefixes, specified by outneighbor masks in vertex order starting at bit zero,
$$
 D_-=(170,220,153,240,97,198,133,16),\qquad
 D_+=(166,220,184,209,97,202,133,16).
$$
Append the same ordinary transitive chain $0\,w\,00$, all arcs forward between blocks. Apices $a\to b$ beat masks $128,18$ respectively on either prefix. Chain letters $2u+v$ give their win bits. Extend the $n$ free bit pairs by $(0,0)$ at each end, and define
$$
 J(w)=\sum_{i=0}^n (u_{i+1}-u_i)(v_{i+1}-v_i).
$$
Then
$$
                       H_+-H_-=2+2J(w).                         \tag{1}
$$
Every stay and every one-bit change costs zero. A simultaneous flip gives $+1$ for $0\leftrightarrow3$ and $-1$ for $1\leftrightarrow2$. Thus the **signed** counts of the two diagonals matter. The square action is bitwise XOR but its two diagonal steps with the same XOR value three are distinguished by the starting corner.

In particular start at 0, read any $n$ trits from $\{0,1,2\}$ and XOR each with the current letter to obtain the next letter. Append 1 if the last letter is 3, and 0 otherwise. This gives exactly $3^n$ distinct words of length $n+1$ with gain two by a reversible local rule. The inverse takes consecutive XORs. Both heights grow as $\Theta(3^n)$ uniformly. Put two distinct apex wins at the starts of the middle and last paths by using singleton slots in the ordinary prefix and a path through the remainder in slot zero. The last two zeros fix the ends of slots zero and one. All $n$ intermediate sites have three possible slots. The upper bound follows by counting all slot allocations. Distinct words need not give distinct counts.

For example with no variable sites the ordinary heights are $68685,68687$. Letter 3 alone gives $184775,184781$ and the word $12$ gives $526005$ on both sides. Equation (1) is certified in the local calculation below.

## A quantitative alternative for arbitrary right terminals

Consider a common transitive word $W=33w00$ of total length $N$, followed by an arbitrary ordinary tournament $D$, all cross arcs forward. The apices have fixed contacts on $D$, the common word letters on $W$, and either apex edge. A second terminal may change **all** these data except the letters on $W$, including the order of $D$ and the apex edge. Let $F(W)$ be the difference of the two Hamilton path counts. Restrict attention to outputs of height at most $Q3^N$ on both sides, $Q\ge1$.

Here is the alternative for a given pair of terminals. For the exact event $F=2$, an identically constant response is understood on the specified guarded words.

1. If one of the four ternary coefficients differs, at most $O((NQ)^2(\sqrt8)^N)$ words succeed.
2. Otherwise, if one of the six binary coefficients below differs, at most $O(QN^2(\sqrt8)^N)$ words succeed.
3. Otherwise only a constant, an endpoint and a sum of two nearest-neighbor terms survive. If either interaction coefficient is nonzero, at most $O(4^N/\sqrt N)$ words succeed.
4. In the remaining case the gain is constant. An exact finite test for it is given by [the twelve guarded equations](chan-pak-terminal-guard-interpolation.md#a-single-guard-removes-four-equations).

**In particular**, at fixed $Q$ even an adaptive choice among terminals of **unbounded order**, with unrestricted information about the input, has only two possibilities. Either some fixed pair realizes constant two on the guarded family, or the union of all successes is $O_Q(4^N/\sqrt N)$. In the latter case no positive fraction of unchanged words survives. This statement permits two independent apex rows on the terminal. With only one distinguished apex, [the stronger exponential barrier](chan-pak-adaptive-marked-cut.md) applies. Taking converses carries the statement to left terminals.

Here is the finiteness argument. Use the [path readings (1) and column (2)](chan-pak-terminal-guard-interpolation.md#path-readings) on each terminal, with $A,B$ the two loss masks. The four ternary coefficients are
$$
                         h,\quad w_A,\quad w_B,\quad R .
$$
Put $L=h+w_A+w_B+R$. Any one terminal column entry lies between zero and $L$. Partition by whether the terminal occupies each of the first two slots. Each occupied slot must end at the appropriate loss. When both later slots have started and the first two end at losses, the column entry equals $L$. Using the four guards to force these conditions gives $H\ge 3^{N-4}L$. Therefore every relevant column has just 24 integer entries bounded by $81Q$. This bounds the menu even if the allowed terminal size or choice rule varies with $N$. If no input meets the height bound the individual upper estimates are immediate.

## Ternary terms and two conditional gradients

Write $\Delta$ for the second value minus the first. Use the decoupling in [adaptive marked cut, (3)](chan-pak-adaptive-marked-cut.md#decoupling-the-first-and-last-contacts). For clarity let $U,V$ be the two loss rows read from the right end of $W$. On independent uniform three-color assignments let $P(U,V)$ be the probability that colors one and two occur and their first sites pass respectively the $U,V$ tests. The one-color functional is
$$
                 I(U)=\tfrac13\sum_i U_i(2/3)^{i-1}.
$$
The left start probability $P_0$ using the two forward win rows is at least $2/9$. For either apex order the terminal column, when all slots are used, is $hmd+w_j m+w_i d+R$, where $m,d$ are success bits of the two end tests in order $i,j$. Average over the two orders and divide by $2\cdot3^N P_0$. The event $F=2$ requires
$$
 \left|aP(U,V)+b I(U)+c I(V)+d_0\right|
                       \ll NQ(2/3)^N,                           \tag{2}
$$
where $(a,b,c,d_0)=\Delta(h,w_B,w_A,R)$. Indeed missing slots have probability $O((2/3)^N)$ and overlapping first and last tests cost $O(N(2/3)^N)$ by the cited argument. All errors multiply bounded column entries.

The new issue is arbitrary signs. Write $p(U)=\sum_i U_i2^{-i}$. When varying $V_i$ with $U$ fixed, its exact coefficient inside (2) is
$$
   \tfrac13(2/3)^{i-1}\big(c+a p(U)+O(|a|2^{1-i})\big).
$$
Conditioned on the first site of color two being $i$, earlier sites are independent fair choices of the other two colors. This gives the first $i-1$ terms of $p(U)$ exactly. Interchanging $U,V$ gives the other gradient. Let
$$
             \tau=\max(|c+a p(U)|,\ |b+a p(V)|).
$$
If $a=b=c=0$ and $d_0\ne0$, (2) already implies the bound by integrality and the trivial word count. Otherwise take $k=0$ for $\tau>1/2$ and group smaller values by $2^{-k-1}<\tau\le2^{-k}$, truncating at $k=N$. For $k>0$, $a$ must be a nonzero integer. Each binary fraction is confined to an interval of length $\le2^{1-k}$, so only $O(1)$ choices for the first $k$ bits of **each** row are possible. The case $k=N$ now costs $O(1)$ words.

Use whichever gradient is largest, say that of $V$, and fix $U$. From position $k+\lceil\log_2 Q\rceil+C$ onward the coefficients have a common sign and magnitudes within one percent of $\tau(2/3)^{i-1}/3$ for an absolute $C$. Leave every second bit free through
$$
              N-\lceil\log_{3/2}(NQ2^k)\rceil-C .
$$
Two different settings are separated by the weight at their first difference up to a positive factor, since $\sum_{j\ge1}(4/9)^j=4/5$. With $C$ large the separation exceeds the entire tolerance in (2). Thus at most one setting works. For fixed $k$ the cost is at most a constant times
$$
  4^{N-k}2^{-(N-k-\log_2 Q-\log_{3/2}(NQ2^k))/2}.
$$
This upper estimate stays valid for an empty free interval. The first and last fixed guards change the count by at most a constant factor. Summation is geometric since $2-(1+\log_{3/2}2)/2>0$. This proves the first alternative.

## The exact binary expansion

Assume the four ternary differences vanish. Absorb the last fixed letter of $W$ into both terminals. By [the guard formulas](chan-pak-terminal-guard-interpolation.md#a-single-guard-removes-four-equations) the same four differences still vanish and now $\Delta v_i=0$. Call the remaining length $m=N-1$ and write $x_s$ for the column of two **win** bits at site $s$, $x_0=0$. Use the readings of these enlarged terminals throughout this section.

For each ordered pair $i,j$ of distinct apices define two matrices $E,D$ and a vector $c$ by
$$
 E_{ii}=\Delta r_{jj},\qquad E_{ij}=\Delta z_{ji},\qquad
 D_{ii}=0,\quad D_{ij}=\Delta r_{ij},\quad
 c_i=-\Delta(r_{jj}+r_{ij}+z_{ji}+S_{ji}).
$$
The six binary coefficients are the two entries of $c$ and four of $B=E+D$. The exact identity is
$$
\begin{aligned}
 F={}&F_0(x_m)+\sum_{s=1}^m 2^{m-s}x_s^\top c
 +\sum_{s<k}2^{k-s-1} x_s^\top B x_k\\
 &+\sum_{s=1}^m x_s^\top(E x_{s-1}+D x_s),                     \tag{3}\\
 F_0(y)={}&\Delta T+\sum_{ij=AB,BA}
       \left((1-y_i)\Delta(q_{ij}-z_{ij}-r_{jj})-\Delta S_{ij}\right).
\end{aligned}
$$
All coefficients are $O(Q)$ by their definitions from slot restrictions, or by expanding the column in a fixed finite linear basis. The absorbed vertex increases the column bound by at most three.

**Derivation.** If both later slots have begun, the column difference is zero. If neither has begun, all sites are in slot zero, giving $F_0$. Pair the remaining cases by the apex $i$ whose win allows the single later slot to start. These are slot one in order $i,j$ and slot two in order $j,i$. In either case denote the last bit vectors of slot zero and the occupied later slot by $y,z$, using zero for an empty initial slot. The start at site $s$ contributes the factor $x_{s,i}$. The two terminal columns after subtraction and addition give
$$
           c_i+E_{ii}y_i+E_{ij}y_j+D_{ij}z_j .
$$
Indeed the first case has multipliers $-\Delta r_{jj},-\Delta r_{ij}$ on $1-y_i,1-z_j$, and the second has $-\Delta z_{ji}$ on $1-y_j$. Their constant terms before expanding these complements sum to $-\Delta S_{ji}$.

There are $2^{m-s}$ assignments after the first occupied site $s$. If slot zero never receives a later site its last vector is $x_{s-1}$. If the other slot never receives another site its last vector is $x_s$. Each of these events has one assignment. For either slot a last site $k>s$ has multiplicity $2^{k-s-1}$. This proves (3), including the different diagonal and adjacent terms.

## Reading half a row or just its turns

With $p=\sum_s2^{-s}x_s$ and $q=\sum_s2^{s-m-1}x_s$, (3) implies
$$
                    F=2^m p^\top(c+Bq)+O(mQ).
$$
Indeed the missing $s\ge k$ part of the product has geometric total $O(mQ)$. Split the word into its first $\lceil m/2\rceil$ and last $l=\lfloor m/2\rfloor$ sites. Replace $p,q$ by their first $l$ binary places from the corresponding ends. After division by $2^m$ the error is $O(mQ2^{-l})$.

If $c$ or $B$ is nonzero take a nonzero affine row $g(q)$ of $c+Bq$. Fix the other forward row and the two reversed halves. At most
$$
               \min(2^l,1+O(mQ)/|g(q)|)
$$
settings of the selected forward half can work, taking the trivial bound at zero. The mean bound over reversed halves is $O(lmQ)$ for $l\ge1$. Indeed a constant nonzero row has magnitude at least one. Otherwise fix all but a reversed half with a nonzero integer coefficient. Its possible values of $g$ have spacing at least $2^{-l}$, so the reciprocal sum after truncation is harmonic. An unused middle site costs a constant. This proves the binary estimate.

Otherwise $D=-E$ and $E$ has zero diagonal. What survives is the exact local formula
$$
                F=F_0(x_m)+\sum_s x_s^\top E(x_{s-1}-x_s).         \tag{4}
$$
If $E\ne0$, leave disjoint pairs of consecutive interior sites free, with one intervening fixed site between pairs. Condition on the other letters. A positive proportion of the pairs have identical two outside neighbors by pigeonhole. For those pairs the summands depending on them give independent copies of the same nonconstant function on sixteen choices. A nonzero mixed coefficient of $x_{s+1}^\top E x_s$ proves nonconstancy whatever the neighbors are. Choose two settings giving different values. A binomial number of pairs have those settings, with mean a positive multiple of $N$. Chebyshev's inequality bounds the chance of less than half that mean by $O(1/N)$. Conditional on the locations of the chosen settings and all other values, fair binary choices remain. The largest atom of their sum is $O(N^{-1/2})$ by the central binomial bound. This proves the third estimate. For $E=0$ the endpoint is fixed and the gain is constant.

## Two independent local directions

Take the converse and swap the two apices to convert a prefix example to a terminal. Then a position of the original chain becomes its reverse-position letter with bits swapped and complemented. The original fixed zero next to the ordinary block becomes an absorbed letter 3. Equations (3) and (4) work for any absorbed letter, without the other fixed guards. The [seventeen readings](chan-pak-terminal-guard-interpolation.md) on these enlarged terminals differ only as follows.

| pair | $\Delta r_{AB}$ | $\Delta r_{BA}$ | $\Delta z_{AB}$ | $\Delta z_{BA}$ | $\Delta T$ |
|---|---:|---:|---:|---:|---:|
| [area](chan-pak-eight-vertex-area.md) | $-2$ | 2 | $-2$ | 2 | 2 |
| diagonal (1) | 2 | 2 | $-2$ | $-2$ | $-2$ |

Both rows have $c=B=0$. Their matrices $E$ are respectively skew and symmetric. On substituting $x_s=(1-v_{m+1-s},1-u_{m+1-s})$ for the original chain letters before the absorbed guard, (4) gives the area law and (1). Explicitly, in the second case the terms involving successive letters contribute $-2\sum(u_i v_{i+1}+v_i u_{i+1})$ and the on-site terms give $4\sum u_i v_i$. The boundary terms leave the constant two since the original word is followed by two zeros. This equals $2+2J(w)$. Thus **both** coefficients permitted in (4) occur in the rational span of actual trades. For sharpness with the specified outer guards, include the absorbed 3 in the fixed terminal and put $w=330z$ in the original area example. The remaining chain is the reversed, bit-swapped complement of $330z00$, hence starts in 33 and ends in 00. The added prefix contributes zero area, so the $\Theta(4^N/\sqrt N)$ estimate is attained.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_terminal_scale_dichotomy.py`. The [checker](../04-computation/experiments/chan_pak_terminal_scale_dichotomy.py) verifies the two finite signature differences directly, the identities on all words through length six, and compares (3) with ordinary path DP on two marked triangles with a nonlocal response, each of four guards and all nonempty words through length four. The numbers of diagonal successes through length six are $1,3,7,25,81,297,1065$.

**OPEN.** The estimates control the number of inputs. They do not turn the remaining local words into distinct ordinary integers. The first two alternatives cannot cover a ternary interval by a fixed menu at the indicated scale. The third can pass that counting test. A general universal gain of two with unchanged order and contacts is also unresolved.
