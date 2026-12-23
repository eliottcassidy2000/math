# Two directed triangles give an exact mask inverse

**PROVED with a finite alphabet.** Consider all ordinary tournaments
whose strong components have at most six vertices and whose ordinal
products are $(g,f)=(45^r,432^r)$ for $r\ge1$. At *any* prescribed
$P,Q$ the inverse problem for the last coordinate $E$ is an explicit
sum of three one-dimensional digit sets. When the relevant two-vertex
contact pattern occurs at least twice the whole interval fills.
The possible $h=g+P-S-E$ then have spacing $2\cdot45^{r-1}$.
Even on a fixed ordinary tournament, changing only contacts can attain
full intervals of this spacing. A matching preserves the contact
weight and Nim sum.

## Why two triangles

Take $H_i,L_i$ indexed by $i\in\mathbb Z/3$. Put $H_i\to H_{i+1}$,
$L_i\to L_{i+\sigma}$, and let $L_i$ beat precisely $H_i$ across the
cut. The sign $\sigma=\pm1$ selects the board. These two tournaments
exhaust the possible components at the given products.

Indeed any individual component must have $g$ supported on $3,5$
and $f$ on $2,3$. On the complete set through six vertices, the
following additive quantity exposes the desired pair of products.
$$
             4v_2(f)-12v_3(g)+9v_3(f)-19v_5(g).
$$

| $(g,f)$ | (1,2) | (3,12) | (5,32) | (15,108) | (15,216) | (27,288) | (45,432) |
|---|---:|---:|---:|---:|---:|---:|---:|
| quantity | 4 | 5 | 1 | 4 | 8 | 2 | 0 |

**FINITE-EXACT.** This table lists all admissible pairs and only
the two boards above attain the last entry. The total quantity is zero,
forcing precisely $r$ copies of the last kind.

## Decode the readings jointly

For $r$ tiles put $p=P/9^{r-1}$, $q=Q/9^{r-1}$. Reject nonintegral
values. By the
[ordinal product formula](chan-pak-adaptive-gap.md#2-an-adaptive-decoder-and-a-large-integer-fiber)
the leftmost digit pair $(p_1,q_1)$ and reduced tail $(p',q')$ satisfy
$$
 p=48^{r-1}p_1+5p',\qquad q=5^{r-1}q_1+48q'.
$$
The 28 digit pairs on these boards all have distinct images under
$(p_i,q_i)\mapsto (p_i\bmod 5,q_i\bmod48)$. Thus the two readings
determine this digit jointly. Remove it, repeat, and require zero
remainders after the last digit. All 28 pairs fix $S_i,T_i$ and
weight. Here are all six with more than one $E_i$.

| $(p_i,q_i)$ | minimum $E_i$ | allowed $(E_i-\min E_i)/2$ |
|---|---:|---|
| $(129,258)$ | 20 | $U=\{0,1,2,4,5\}$ |
| $(258,129)$ | 134 | $U$ |
| $(200,200),(187,187)$ | 64 | $V=\{0,3,4\}$ |
| $(201,201),(186,186)$ | 66 | $W=\{0,3\}$ |

Let $a,b,c$ count the digits of type $U,V,W$. Form $h_{\max}$ by
using all local minima. Then the **entire** possible set is
$$
 h_{\max}-2\cdot45^{r-1}(aU+bV+cW),
$$
where coefficients denote repeated Minkowski sums and the empty sum is
$\{0\}$. Indeed all cross terms are determined by the decoded digits.
In particular if $a\ge2$ or $a,b\ge1$ the sum is exactly
$[0,5a+4b+3c]_{\mathbb Z}$, since $U+U=[0,10]_{\mathbb Z}$,
$U+V=[0,9]_{\mathbb Z}$ and further summands leave no gaps.

## Keeping the labels

Use the matching $M_i=\{H_i,L_{-i}\}$. For $(129,258)$ its three
values of $E_i$ in index order are $(28,22,20)$ for the positive
sign and $(30,24,24)$ for the negative sign. Hence the matching
retains *all* options on either board. Complementing the mask gives
the second row of the table. Taking symmetric difference with the
set of all $H$ or all $L$ gives the two three-contact patterns on each
board, again retaining all its options. The simultaneous cyclic shift
acts transitively on each triple of equal relative index, explaining
why the matching suffices. In fact $-i-i\equiv i\pmod3$ takes each
relative index once.

Assign $H_i,L_{-i}$ to positions $2i+1,2i+2$ after an odd offset.
Every matched pair has XOR one in absolute positions, and symmetric
difference with a fixed set preserves equality of XORs. An initial
contacted singleton supplies an odd offset for all sites. It preserves
the differences of $h$ and gives fixed new readings within the family.
This construction allows adjacent contacts.

**Fixed board.** On the positive board alone the first row becomes
$U'=\{0,1,4\}$. The identity $2U'+2V=[0,16]_{\mathbb Z}$ gives
a mask-only interval, extending to every $a,b\ge2$ with span $4(a+b)$
in the indicated units, choosing $a$ first-row and $b$ third-row tiles.

## The prime boundary

For $r\ge2$, $9^{r-1}$ divides both readings. In particular $P$
cannot be prime. For $r\ge3$ also $3\mid h$ by the product formula.
At $r=2$ the exact test is different. Each local tile satisfies
$p_i\equiv q_i\equiv-S_i\equiv-T_i\pmod3$, so
$$
        h\equiv p_1 q_2 + S_1 T_2\equiv2p_1 q_2\pmod3 .
$$
This can be nonzero, for example with both digits $(200,200)$.
An attached height $(\alpha+\beta)h+\beta(g+S)+CP$ is always
divisible by three for $r\ge3$. At $r=2$ it is divisible by three for
the ordinary nine-terminal coefficient $18369$. With a coefficient
prime to three, including the scaled nine-terminal coefficient, use the
displayed test. A surviving residue gives no primality guarantee.

**Reproduction.** Run
`python3 -B 04-computation/experiments/chan_pak_six_45.py`.
It uses the order-six enumeration from `chan_pak_six_29.py`, checks
all 128 masks on the two boards, the digit table, the matching and
the finite interval identities.
