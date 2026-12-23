# A legal contact row determines the missing height from two readings

**PROVED with finite lemmas.** Use the singleton and ordinary-four
alphabet of the [adaptive gap](chan-pak-adaptive-gap.md). Call a row
legal if it has no adjacent ones in the ordinary site order, as in
Zeckendorf representations. Allow the four's vertices to be put in
any local order, separately for every occurrence. The four still has
its intrinsic indices and arcs $(2,12,9,1)$ in bit notation.

1. **Rigidity.** Among legal rows, $(g,f,P,Q)$ determines the entire
   profile, including $E$ and $h$. The only freedom in the intrinsic
   tile word is permuting inactive tiles within runs of inactive
   tiles. This covers touching fours, any number of fours, and even
   different labeling conventions for the competing words.
2. **Decision.** The [determinant inverse list](chan-pak-recursive-interval.md#8-an-integer-obstruction-from-the-determinant)
   becomes an exact decision procedure in time polynomial in the input
   bit length for legal strong hosts in that construction, with prescribed
   gap multiplier $x$ prime to five and target count. One may additionally
   prescribe weight and Nim sum.
3. **Sparsity.** With a predetermined labeling schedule, only
   $O(X^{1-1/1100})$ positive integers $x\le X$ occur as $P$ on a legal
   strong host, even with unrestricted products, sizes and adjacent
   fours. The labeling may depend on the total counts of each tile
   type and on how many of each precede the given four, including the
   absolute position rule. It is fixed before the gap and word are
   chosen. The exponent here makes no claim for adaptive relabelings.

Thus the [independent changes of E](chan-pak-recursive-interval.md#7-an-independent-arithmetic-progression-at-each-level)
cannot be made legal within this alphabet, even once. The legal
five-vertex tile in that note leaves the alphabet. The result does
not rule out changes in $Q$ at the same $P$, or realizations by
other tournaments.

## Recover the first active tile

Use $D=f-g-Q$ for the complementary split count, distinct from
the defect in the determinant argument. Concatenation gives
$$
 P_{LR}=f_RP_L+g_LP_R,\qquad D_{LR}=g_RD_L+f_LD_R.
$$
Here $0\le P,D\le f-g$. Both vanish precisely for an inactive word,
one with no contacts. For a singleton $P=D$ is its contact bit.
For the four, $f=32,g=5$ and the contributions to $(P,D)$ from its
four intrinsic vertices are
$$
                  (5,7),\ (7,5),\ (9,6),\ (6,9).
$$
These add over the marked set since each split has at most one
first vertex on the second path and at most one last on the first.
The [checker](../04-computation/experiments/chan_pak_legal_inverse.py)
uses the profiles from the adaptive calculation.

Only three necessary consequences of legality enter the decoding.
There are at most two contacts in a four. Consecutive active
singletons are impossible. A four with two contacts cannot sit
between two active singletons since its two interior positions
are adjacent. These conditions are independent of all local labels.

Suppose $D>0$, put $v=v_2(D)$, and form the exact readings
$$
                   R=2^v P/f,\qquad T=2^{-v}D/g .
$$
Before the first active tile let the inactive tiles have products
$2^t$ and $5^k$ for $f$ and $g$. For a nonempty prefix $H$ starting
at this first active tile put
$$
  a=v_2(D_H),\quad (p,d,G,U)=(P_H,D_H/2^a,g_H,f_H/2^a).
$$
The first tile determines $a$ since its $D$ is positive and smaller
than its $f$, and all $g$ are odd. Thus $v=t+a$. The remaining
suffix $Y$ gives
$$
 R=\frac{5^k}{U}(p+G P_Y/f_Y),\qquad
 T=\frac{d+U D_Y/g_Y}{5^k G}.
$$
Allow $f_Y=g_Y=1$ and $P_Y=D_Y=0$ at the end. For **every** such
prefix we therefore know
$$
 R\in 5^k[p,p+G)/U,\qquad
 R\equiv 5^kp/U\pmod{5^kG},\qquad
 T\equiv d/(5^kG)\pmod U.                                      \tag{1}
$$
The second test uses powers of five and the third uses powers of
two. Every corresponding denominator is a unit.

### A finite disjointness test

Compare candidates with initial inactive four counts differing by
$c\ge0$, larger count first. Already for a single active tile the
real interval before the factor $5^k$ lies inside $[5/32,16)$.
Consequently $5^c<16\cdot32/5$, so $c\in\{0,1,2\}$. Write the
states as $(p,d,G,U)$ and $(q,e,H,V)$, using $H$ here for the
second product. Canceling the common power of five, (1) requires
$$
\begin{aligned}
 5^cpV&<(q+H)U,\qquad qU<5^c(p+G)V,\\
 5^cpV-qU&\equiv 0\pmod{\min(5^cG,H)},\\
 dH-e5^cG&\equiv 0\pmod{\min(U,V)}.
\end{aligned}                                                   \tag{2}
$$
Start with all pairs of the eleven possible first active tiles,
discarding identical starts when $c=0$ and counting unordered pairs
then. Order the active singleton before the four masks and the
masks numerically. Retain only (2). Extend the smaller of $U,V$,
the first on a tie, by every tile permitted by the three necessary
rules. Appending $(P_i,D_i,g_i,f_i)$ updates a state to
$$
              (pf_i+GP_i,\ dg_i+UD_i,\ Gg_i,\ Uf_i).
$$
Retain only (2) again. Any finite word may be continued indefinitely
by inactive singletons without changing $R,T$, so a surviving true
ambiguity could never disappear.

**FINITE-EXACT.** The numbers of surviving pairs from zero through
ten extensions, retaining histories, are
$$
                         7,1,1,2,3,6,3,6,2,4,0 .
$$
This proves uniqueness of the first active tile and $k$. Then
$t=v-a$ determines the number $t-5k$ of preceding inactive
singletons. Every inactive run with these products has the same
profile $(5^k,2^t,0,2^t-5^k,0,5^k,0)$. It also has the same length
and all its bits are zero.

Cancel the run and active tile using the two product formulas
and repeat. If $D=0$ only an inactive run is left. This proves
rigidity, including $h=g+P-S-E$. In particular no ambiguity of
local labeling can change the intrinsic masks.

## An exact inverse test

For a candidate from the determinant list, enumerate the possible
first active tile and $0\le k\le\log_5 g$. Test (1) through ten
further tiles, retaining a choice if some continuation survives.
There is at most one choice by (2), since the two tests could
otherwise follow those continuations for ten extensions in total.
Reject failed divisibilities and impossible counts at cancellation.
The result is a canonical word or rejection. Recompute the actual
profile and check the requested count and the first active condition
for strength. With $5\nmid x$ the cited list has $O(\log^2 x)$
entries, and the word length is $O(\log x)$. Each step has bounded
lookahead independent of $x$. The per-tuple decoder also works
when $5\mid x$, where the same list size need not hold.

For arbitrary local labels a final dynamic program tracks the last
bit, weight and XOR of occupied one-based positions. For each four
try all permutations of its intrinsic mask, rejecting any internal
or boundary adjacency. For a fixed intrinsic ordering use just that
mask. Run permutations do not change the absolute position of any
active tile or the counts of preceding tiles of each kind. There
are polynomially many states since the XOR is below twice the
positive word length. The second contact row in this attachment
has just its fixed last bit. This completes the exact decision in
the restricted grammar.

## Why legal gap multipliers are sparse

Raw word counting does not suffice. At a binary width cost of one
for a singleton and five for a four, the legal-bit matrix is
$L=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)$.
A singleton contributes $L/2$ and a four $L^4/32$ at radix two,
so the sum has eigenvalue $\phi/2+\phi^4/32>1$. We count fewer
representatives by preserving only the gap.

Fix the total counts of each tile type and the schedule. Read until
the fifth singleton or the second four, whichever comes first.
Complete chunks have exactly the following forms, with $S$ for
singleton and $B$ for four here.

* Five singletons.
* One four among $j$ singletons, then a four, $0\le j\le4$.
* One four among four singletons, then a singleton.

Given the contact bit immediately before a chunk, merge the
possibilities **before the final tile** in each of the latter
cases by the common value $P$. Prefer an ending zero whenever
available. This preserves compatibility with every following
letter and leaves both products unchanged. The final tile and
all later labels are unaffected, since the numbers of preceding
tiles of each kind are unchanged. The operation need not preserve
$Q$, the height or the Nim sum.

Use terminal costs $(1000,613)$ for endings zero and one. Appending
a free four gives costs $L^4(1000,613)^t=(6839,4226)^t$ before
radix division, and a singleton gives $(1613,1000)^t$. For $j$
singletons and one four let $b_0,b_1$ be the merged counts by ending.
There are $24^{j+1}$ possible lists of local permutations for that
one four's possible starts. For each incoming bit maximize
$6839b_0+4226b_1$ over the lists, and at $j=4$ also maximize
$1613b_0+1000b_1$ separately.

**FINITE-EXACT.** The two rows of maxima are as follows.

| incoming bit | $j=0$ | 1 | 2 | 3 | 4 | final singleton at $j=4$ |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 46873 | 140619 | 321272 | 663061 | 1271410 | 300142 |
| 1 | 28969 | 82681 | 198557 | 403953 | 776324 | 183266 |

The checker considers all 16,617,648 lists including the incoming
bit. For a four of digit $p$ between singleton words of binary
values $x,y$ with $i,j-i$ sites, its key is
$(32x+p)2^{j-i}+5y$.

Divide the first five columns by $2^{j+10}$ and the last by $2^{10}$.
Add $L^5(1000,613)^t/32$ for the all-singleton case. Relative to
the incoming costs the two bounds are
$$
        16225092/16384000,\qquad 9937234/10043392,
$$
both below $991/1000$. Every complete chunk has binary width at
most 14. Thus replacing radix two by $2^{1-1/1100}$ still gives
strict contraction, since $(991/1000)^{1100}2^{14}<1$.

Summing over chunk depths by the geometric bound, including a
bounded unfinished part, gives $O(f^{1-1/1100})$ distinct digits
for given products. To sum over all counts at width $n=\log_2 f$,
retain the strict slack in the contraction, choosing a slightly
larger saving before absorbing the $O(n)$ possible products.
Strength gives $P<f\le32P/5$ by the
[active first tile bound](chan-pak-placement-hole.md).
Summing over widths gives the stated estimate. No claim is made
about the density of general Hamilton counts.

Run `python3 -B 04-computation/experiments/chan_pak_legal_inverse.py`.
In addition to the two finite lemmas the decoder and digital test
recover the profiles and statistics of all 2,347 arbitrarily
relabelable legal traces of one to three tiles.
