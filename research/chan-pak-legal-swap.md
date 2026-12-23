# Exact spacing from a legal swap on one chain

**PROVED with finite certificates.** For each of the following infinite
progressions of widths $N$ there are exponentially many distinct positive
integers $x$ giving a rectangle of ordinary Hamilton counts
$$
 \{H,H+s,H+480x,H+s+480x\}.
$$
The first progression has $s=-2$, the smallest possible nonzero absolute
spacing by parity. The other two have $s=-10,50$. All four tournaments are strong
on $N+11$ vertices. They use the same transitive chain, one pair of
nine-vertex terminals, and two contact rows with no adjacent ones.
Within each rectangle both rows retain their weights and Nim sums.
For each width one can even hold these statistics fixed across exponentially
many rectangles. The heights and $x$ vary across rectangles.

Use the [corrected transfer](chan-pak-spliced-independent-apices.md)
with letters $2u_i+v_i$, apex arc $a\to b$, and terminal slot readings
$(g,k,z)$ or $(g,k,z+240)$. We use the first pair from
[five terminal motion](chan-pak-five-terminal-motion.md) and a new pair for the middle step
(certified in the checker below), then the pair from [quintic gaps](chan-pak-quintic-gaps.md). Write $[w]$ for a big-endian
binary value, $w^*$ for reversal at fixed length, and use one-based
positions for the Nim sum (XOR of occupied positions). As in the
[fixed-row cut](chan-pak-localized-nim.md),
$$
 x=X(u,v)=c_3/2=\sum_{i<j}2^{j-i-1}3^{N-j}(u_iv_j+v_iu_j).
$$

## The exact change

Set
$$
 A(u,v)=\sum_{j<i}(u_i v_j-v_i u_j)
 \big(2^{i-j-1}-\mathbf 1_{i=j+1}\big).
$$
Exchanging the two rows changes $(c_1,c_2,c_3)$ by
$(A(u,v),[u]-[v],0)$. Indeed relabeling the apices turns the exchange
into reversal of their mutual edge. In the corrected run formula the
edge terms are $eE(F-XJ)$ and $eEJ$, using the notation of that formula.
The $eEF$ term cancels. With the middle gap empty, a first site $j$ in
the final gap leaves $2^{N-j}$ choices, giving the binary difference.
If the last site in the initial gap is also specified at $i$, then for
$i>j$ there are $2^{i-j-1}$ choices. For $i<j$ only $j=i+1$ works, with
one choice, giving the subtracted term.

Take a core $u$, $v=u^*$ and outer fields $Z,W$ common to both rows.
Suppose $Z$ ends and $W$ begins in zero. Put $d=[u]-[v]$,
$\delta=A(u,v)$ and $r=|W|$. Expanding across the two cuts gives
$$
 A(ZuW,ZvW)=\delta-d([Z]+[W^*]).
$$
Indeed the left cut contributes $([u^*]-[v^*])[Z]$ and the right cut
contributes $-d[W^*]$. The boundary zeros suppress the adjacency
corrections. Thus the change at either terminal is exactly
$$
 s=g\delta+d\left(k2^r-g([Z]+[W^*])\right).
$$

For any integer $m\ge0$, use $N=2r+5+|u|$ and the data below.

| $(g,k,z)$ | $u$ | $r$ | $d$ | $\delta$ | $t=k2^r\bmod g$ | $s=g\delta+dt$ |
|---|---|---|---:|---:|---:|---:|
| $(1969,32996,282339)$ | 10000010 | $124+3560m$ | 65 | $-48$ | 1454 | $-2$ |
| $(2245,36164,302271)$ | 1010 | $140+224m$ | 5 | $-4$ | 1794 | $-10$ |
| $(809,17560,177435)$ | 1010000 | $174+808m$ | 75 | $-50$ | 540 | 50 |

**FINITE-EXACT.** Each increment of $r$ is divisible by eight and its
power of two equals one modulo $g$. With prefix length $r+5$, the first
pair of cores occupies positions $\{2,8\}$ and $\{3,9\}$ translated by
a common multiple of eight. Their low three XOR bits agree and the same
two high parts occur in each. For the middle pair the sets are $\{2,4\}$
and $\{3,5\}$ with common XOR six. For the last pair they are
$\{4,6\}$ and $\{8,10\}$ up to the same translation convention. Each
pair has two identical high parts internally and low XOR two.

Take $M=(k2^r-t)/g$. This is even and its $r+5$ bits begin with the
legal five-bit integer part of $k/g$, respectively 10000, 10000 and 10101.
Put these five bits in $Z$. In the remaining $r$ places assign the bits
alternately to $W^*$ and $Z$, starting with $W^*$, writing zero in the
unused lane. Then $[Z]+[W^*]=M$. Both lanes are legal, and evenness gives
the two boundary zeros. Common sites cancel in each comparison of weights
and Nim sums. Both apices beat the first vertex, so the chain and terminal
give strong connectivity. The core exchange has the asserted step, while
the terminal exchange has step $240c_3=480x$.

## Distinct multipliers

The $r$ fractional bits of $M$ are the first $r$ binary digits after the
point in $k/g$. The remainders recur with the stated periods. The
fractional digit at positions 20, 12 and 6 respectively is an isolated one, flanked by zeros. Allow this digit and
each of its periodic repeats in the first half of the fractional field
to choose either lane independently. There are $\Omega(r)$ such digits.

These choices give distinct $x$. For a common site $j>1$ changed from
00 to 11 the increase in $X$ lies between
$$
 L_j=2^{j-1}3^{N-j}\qquad\text{and}\qquad 2L_j.
$$
The first site alone gives the lower bound. Filling all other sites gives
at most $2(2^{j-1}-1)3^{N-j}$ from earlier sites and less than $2\cdot
3^{N-j}$ from later ones. For two assignments let $j$ be the first
differing site of $Z$. Subsequent differing sites there are spaced by
at least eight. All their mirrors, including the mirror of $j$, are at
least $r$ sites past $j$. Telescoping single-site changes, the total
possible competing contribution divided by $L_j$ is bounded by
$$
 2\sum_{h\ge1}(2/3)^{8h}+2\sum_{h\ge r}(2/3)^h<1.
$$
This proves injectivity. Each weight and XOR has $O(N)$ possibilities,
so pigeonholing costs only a polynomial factor.

## Why independent disjoint switches stop

An arbitrary pair of nontrivial row exchanges in disjoint intervals
cannot both be independent at fixed $x$. For a left interval with rows
$p,q$ and a right interval with rows $a,b$, put
$F(y)=\sum_i2^{i-1}3^{|y|-i}y_i$. The mixed difference of $X$ is
$$
 -2\cdot 2^{\text{intervening length}}3^{\text{tail length}}
 ([q]-[p])(F(b)-F(a)).
$$
Only cross pairs survive. This is nonzero since fixed-length binary
values are injective and $F$ is injective by reading from the right
modulo three. Thus even the two-switch square fails. The construction
above attains one exchange and uses terminal variation for the other axis.

There is a related bound when one nonzero row $v$ is entirely fixed.
At most two pairwise disjoint intervals can each support a nontrivial
change of the other row preserving $x$. By the fixed-row cut the prefix
before the first one of $v$ is forced. Trim each interval to actual
changed endpoints. No interval lies strictly after the last one of $v$,
by injectivity of $F$.

For an interval of length $\ell$, write $L$ for the binary value of the
preceding part of $v$, $B$ for its interval word and $C$ for the part
after the interval through the final one, empty if none remains. Set
$h=|C|$. A change of the first row's interval $S$ satisfies
$$
 0=\Delta X(S,B)+L\Delta F(S)+3^{-h}F(C)\Delta[S]
$$
by splitting pairs and dropping trailing powers of three.
Since $F(C)<3^h$, $|\Delta[S]|<2^\ell$, and
$0\le X(S,B)\le 3^\ell-2\cdot 2^\ell+1$ by filling both rows,
we have $L<3^\ell$. Also $3^h\mid\Delta[S]$ since a nonempty $C$
ends in one, so $3^h<2^\ell$. For three intervals in increasing order,
$h_1\ge\ell_2+1$ and $L_2\ge2^{\ell_1-1}$. This would give
$$
 3^{\ell_2+1}\le3^{h_1}<2^{\ell_1}\le2L_2<2\cdot3^{\ell_2},
$$
a contradiction.

**OPEN.** Overlapping or coupled changes are outside these bounds.
The rectangles locate exact short steps at both ends of many long gaps.
They do not fill a prescribed gap or give a prescribed prime height.

The [checker](../04-computation/experiments/chan_pak_legal_swap.py)
uses the three certified terminal pairs, the period tests and the independent
run transfer. At the initial widths it explores all assignments to
greedily selected isolated sites separated by at least eight in the first
half of the fractional field, giving four distinct gaps at width 261,
32 at width 289 and 64 at width 360. Run
`python3 -B 04-computation/experiments/chan_pak_legal_swap.py`.
