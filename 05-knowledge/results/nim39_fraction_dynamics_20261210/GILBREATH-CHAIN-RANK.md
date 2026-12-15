# Prime rank forces minority sites in positive intervals

**PROVED using the existing finite prime panel.** Take the triangle on consecutive odd prime half-gaps from 3. For every target at column $0\le x\le16,384$, depth $s\ge268,599,296$ and height at least two, take **any** [positive chain](GILBREATH-CHAINS.md) to it. On each positive word $v^{(i)}$ put
$$
                 K_i=\min(\#\text{even entries},\#\text{odd entries}).
$$
Then simultaneously
$$
 \boxed{\quad\sum_i K_i\ge2,048,\qquad
        \sum_{i:t_i>50,331,648}K_i\ge1,664.\quad}                       \tag{1}
$$
Here $t_i$ is the end time of the stage. A stage straddling the cutoff is retained in full. The target can be the wall itself, including a first failure with height two.

Even difference gcd contributes zero. For odd $q_i$ there are at least $K_i$ sites strictly above the minimum of that stage, each of height at least $q_i+1$. In particular on a $\{1,4\}$ predecessor of a raw six the charge is at most the number of fours. Across stages these are distinct cells on different rows. There need not be 2,048 different input gaps, payments or stages. When the final height is two, its final stage contributes nothing and all contributing stages have $q_i\ge3$.

The proof uses the [prime rectangle](GILBREATH-TURN-RANK.md#a-prime-rectangle-common-to-every-endpoint-and-direction). The earlier path count charges a skipped sibling or an odd turn. Here the charge is to a whole interval and **does not depend on how a winner turns inside the interval**. A single minority site can produce many such turns. The chain need not even select an actual winner path.

## General binary result

Write $f_i=(p_i-1)/2\bmod 2$ on prime labels, or use an arbitrary binary word. With $\Delta f_i=f_i+f_{i+1}$ over $\mathbb F_2$, the row-$r$ parities of the gap triangle are $\Delta^{r+1} f$. Begin with an anchor gap and enlarge the gap interval on both sides in stages, by arbitrary nonnegative integers $l_i$ on the left and $h_i$ on the right. Here $h_i$ denotes a length, not a height. At the start of a stage the old interval has $r+1$ gaps. The observed panel is all $l_i+h_i+1$ readings of $\Delta^{r+1}f$ on the enlarged interval of labels. Let $K_i$ be the parity minority count on this panel. Positive chains have exactly this geometry, with $r=t_{i-1}$, $l_i=j_i$ and $h_i=d_i-j_i$.

On any rectangle of consecutive final labels of dyadic width $B=2^b\ge2$, in row-major order, let $\rho$ be its rank over $\mathbb F_2$ **after XOR of consecutive rows**. For any integer $a\ge0$,
$$
 \rho\le\left\lfloor\frac{a+1}{B}\right\rfloor+
           \sum_{t_i>a,\ K_i>0}(2K_i+6)
 \le \left\lfloor\frac{a+1}{B}\right\rfloor+8\sum_{t_i>a}K_i .           \tag{2}
$$
No number of stages or bound on the final depth occurs in the coefficient. In particular a constant-parity panel can add an arbitrarily long interval free of charge.

Use $B_k(z)=\binom zk\bmod2$ for all integer $z$, equivalently the coefficient in the formal series $(1+u)^z$. The identities used below are
$$
 \Delta B_k=B_{k-1},\qquad
 B_k(-z)=B_k(z+k-1),\qquad
 B_{D-1}(z)=1[z\equiv D-1\bmod D]\quad(D\text{ dyadic}).
$$
They follow from Pascal, reflection of negative binomials modulo two, and submask expansion. Terms $B_k(i+A)$ can be added on the entire integer line. Only the specified part of the interpolated word has to agree at each stage.

## Interpolate a dyadic extension

Interpolate the two labels at the anchor by a polynomial in this binomial basis of degree at most one. Within a stage take the binary expansions of its two added lengths and process their powers $D$ in decreasing order, breaking ties either way. If $p$ positions have already been added in this stage, then $D\mid p$. Write $R=r+p$ and $c$ for the current leftmost gap index. In the direction of extension use
$$
 z=i-c\quad\text{on a right addition},\qquad
 z=c+R+1-i\quad\text{on a left addition}.
$$
The current label interval is $0\le z\le R+1$. Its interpolant has degree at most $R+1$, so $\Delta_z^{R+1}$ is constant everywhere. Let $w_0,\ldots,w_D$ be the actual $\Delta_z^{R+1}$ readings after enlargement. The current constant is $w_0$.

At the beginning of the stage write the whole observed panel as a constant plus a binary error vector of weight $K=K_i$, choosing either baseline on a tie. At the current jump the readings $w$ are a portion of $\Delta^p$ of that panel, reversed for a left addition. Denote the error contribution by $e_0,\ldots,e_D$. The baseline stays constant or vanishes. With $J=R+D$ add the following function to the interpolant:
$$
 e_0 B_{J+1}(z+D-1)+e_D B_{J+1}(z)
       +\sum_{j=1}^{D-1}e_j B_J(z+D-1-j).                             \tag{3}
$$
Every term vanishes on the old interval. Its $(R+1)$st difference on $0,\ldots,D$ is, respectively, the indicator of $1,\ldots,D$, the indicator of $D$, or the singleton $j$. Thus the added differences are zero at the old origin and $e_0+e_j=w_0+w_j$ at each new position. Each new label is determined in order by the new difference with coefficient one on its newest endpoint. The corrected interpolant is exact and its degree is at most $R+D+1$. For $D=1$ the first two terms coincide and can cancel.

## Why the charge is independent of the length

**Small powers $D<B$.** Every nonzero shift in the expansion of $\Delta^p$ is a multiple of $D$, since $D\mid p$. A single original minority site can therefore reach only a single residue modulo $D$ in the new readings. It can contribute at most one interior term or two endpoints. There are at most two jumps of this size. If there are two, they go in opposite directions. The center error for the second is exactly $e_0+e_D$ from the first since $\Delta^D=1+S^D$. For any single original site contributing twice in the first jump, its second center contribution is zero. It can then contribute at most one term there. Thus both jumps together cost at most three per site. At $D=1$ they cost at most two because of cancellation in (3). Linearity and subadditivity give at most $(3b-1)K$ terms at the small powers.

**Large powers $D\ge B$.** These can be arbitrarily numerous. Group all their terms by the pair (order modulo $B$, shift modulo $B$) in the positive orientation $B_k(i+A)$. Let $c_*$ denote the original pivot column at the start of this stage. At every such jump $c\equiv c_*\pmod B$ and $R\equiv r\pmod B$.

* For an original minority at absolute column $m$, any interior term has the pair $(r,-m-1)\bmod B$. On a right jump $m\equiv c+j\bmod D$, and on a left jump $m\equiv c-j\bmod D$. In the latter case reflect $B_J(c+J-i-j)$ to $B_J(i-c+j-1)$.
* The endpoint terms have just the two possible pairs $(r+1,-c_*)$ and $(r+1,-c_*-1)$ modulo $B$, by (3) and reflection.

A whole group with one pair has rank at most two, **in total**. At a panel address $i=i_0+Bu+v$, $0\le v<B$, separate the carry out of $v+((i_0+A)\bmod B)$. For a common pair the low submask test and both carry classes are the same functions of $v$ in every term. Only their two multipliers on $u$ vary. Negative arguments can be handled by adding a sufficiently large power of two. Consequently the large powers cost at most $K+2\le3K$ groups when $K>0$, and none when $K=0$. Each small term also costs rank at most two. This first count gives $2(3b+2)K$ per stage, yielding the earlier bounds 187 and 152. Two further observations remove the dependence on $b$.

**Merge the endpoint phases.** If any endpoint term occurs, some original minority lies in the pivot class $m\equiv c_*\pmod B$. Indeed $\Delta^p$ uses only shifts divisible by $D$ and both endpoints are in that same class. When an endpoint shift satisfies $A\equiv-c_*\pmod B$, expand
$$
 B_{J+1}(i+A)=B_{J+1}(i+A-1)+B_J(i+A-1).
$$
The second pair is already among the $K$ allowed interior pairs, using that pivot-class minority. This leaves at most $K+1$ groups in all at the large powers.

**Price the small powers in the other direction.** At the end of the large jumps suppose the old label interval is $[c',c'+R'+1]$. All remaining additions together have length $\le2B-2$. The entire correction from the small powers vanishes on that old interval and has degree at most $R'+1+2B-2$. Expanding it about $c'$ therefore uses only
$$
                    B_k(i-c'),\qquad R'+2\le k\le R'+1+2B-2 .
$$
This follows by triangularity on the consecutive zeros, including when the additions extend to the left. Put $i_0-c'=Bg+z$ with $0\le z<B$. On the rectangle expand
$$
    B_k(B(u+g)+z+v)=\sum_{j\ge0}B_j(u+g)\, B_{k-Bj}(z+v)
$$
with negative orders zero. Since $0\le z+v\le2B-2$, the entire correction uses only vertical vectors with
$$
                R'+2-(2B-2)\le Bj\le R'+1+2B-2 .
$$
That interval has diameter $4B-5$, so there are at most four vectors. This charge is independent even of the number of minority sites. If $K=0$ every correction vanishes. Otherwise the combined rank is at most $2(K+1)+4$. Row differencing cannot increase it.

Finally all stages ending by time $a$ and the anchor together give one interpolant of degree at most $a+1$. The expansion of $(1+z)^{Bu}=(1+z^B)^u$ shows its column vectors lie in the span of $B_j(u)$ for $0\le j\le\lfloor(a+1)/B\rfloor$. Row differencing kills the constant. This proves (2).

## Prime consequence and test

Use the [rank-16,384 panel and its exact checker](GILBREATH-TURN-RANK.md#a-prime-rectangle-common-to-every-endpoint-and-direction), starting at odd-prime rank 16,385. Its last label has rank 268,599,296. At the indicated targets it lies inside the final label interval. Subtracting zero or 3,072 for the early part and dividing by eight proves (1). The sharper version says that if only $J$ stages contribute after the cutoff, they must contain at least $6,656-3J$ minority sites. Before any cutoff the corresponding bound is $8,192-3J$ for $J$ contributing stages in total.

**FINITE-EXACT.** Run `python3 -B gilbreath_chain_rank.py` here. The [checker](gilbreath_chain_rank.py) checks the interpolation after every jump, the per-power counts and the joint residue pairs. It tries every binary word of lengths 3 through 9 with every proper nonempty starting gap interval, 28,672 cases with 64,092 added terms. A further 2,500 seeded examples include offsets and extensions up to 94 on each side, with 119,498 terms.

**OPEN.** This gives actual minority sites even on the sparse exceptional family of the [chain census](GILBREATH-CHAINS.md). What would help next is to force a growing supply of separate ancestors from those sites, or to count high-rank panels at more scales without charging one minority repeatedly. A fixed rank alone cannot defeat a growing sequence of small payments.

