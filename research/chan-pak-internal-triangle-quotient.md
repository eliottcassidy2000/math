# Chan–Pak | An internal triangle fixes the class modulo three

**PROVED.** For every sufficiently large real $X$, every
$2\le s\le (\log_2 X)/35$ integral, every odd $z$ and every
$\rho\in\mathbb Z/3$, there is a strong tournament of order $O(\log X)$
with two disjoint triangles and a third meeting both, whose directed
Hamiltonian path count satisfies
$$
 H\equiv z\pmod {2^s},\qquad H\equiv\rho\pmod 3,\qquad
 |H-X|\ll X^{2/5}.
$$
In particular for an odd integer $X=23+2n$ take
$s=\lfloor(\log_2 X)/35\rfloor$, $z=\rho=X$ in their respective rings.
The remaining signed quotient is an **integer** with
$$
 H=X+3\cdot 2^s Q,\qquad |Q|\ll X^{13/35}.
$$
This applies to both prime classes with no logarithmic phase restriction.
Forcing $Q=0$ remains **OPEN**.

The proof moves the triangle in the
[two recursions construction](chan-pak-two-recursions-and-exact-counts.md)
from the beginning of the spine to an internal position. Doing this
arbitrarily far right could cost as much as the target itself. The useful
position is the left edge of a controlled palindrome, where the prefix
has size $O(X^{2/5})$ and separate interior mirror pairs are available
for dyadic corrections.

## Exact count including the paths crossing both boundaries

Keep the companion notation $G$ for the ordinary one-apex count. Write
$b=t10w$ with $t,w$ nonempty, $P$ the binary integer of $t$, $V$ that
of the reversed complement of $w$, $I=[t\text{ ends in }1]$ and
$J=[w\text{ starts in }0]$. Replace the indicated 10 by a directed
triangle $C$. Order all arcs forward between blocks $t,C,w$, with $t,w$
transitive internally. An apex $v$ beats two vertices of $C$ and exactly
the 1 sites in $t,w$.

By the [odd-cycle packing identity](chan-pak-disjoint-triangle-cost.md)
every odd cycle has weight two in a vertex-disjoint packing. Only $C$
can occur without $v$. Split by the first and last blocks visited after
leaving $v$ on its cycle. The restriction to $v,C$ contributes 5
including the empty packing. Cycles confined to $v,t$ or $v,w$
contribute $3(G(t)-1)+3(G(w)-1)$, with the unused $C$ free.
From $C$ to $w$ the contribution is $2(3V+J)$ by the companion
calculation. From $t$ to $C$ it is $3P+I$ by reversal of all arcs and
spine order, with one allowed endpoint in $C$.

For a cycle starting in $t$ and ending in $w$, first fix its starting
win and final loss and choose any subsets after the start in $t$ and
before the end in $w$. Summing these choices gives $PV$. Its number of
vertices in $C$ may be 0, 1, 2, 3. Each possibility has weight 3 before
the cycle's own factor 2. At 0 this counts the unused triangle, and at
the other three lengths it counts directed paths in $C$. Two lengths
give the required parity. Thus the crossing contribution is exactly
$12PV$ and
$$
 H=3G(t)+3G(w)-1+(3P+I)+2(3V+J)+12PV.
$$
The ordinary weighted inversion formula gives
$$
 G(t10w)=G(t)+G(w)-1+2P+2V+2+4PV.
$$
In particular **all** the $PV$ terms cancel in the comparison, leaving
$$
 H=3G(b)+K,\qquad K=-4-3P+I+2J.
$$
This $K$ is even as $P\equiv I\pmod2$. Its class modulo three is
set independently of the earlier bits by a four-bit word.

| $I$ | $J$ | word ending $t$, containing 10, starting $w$ | $K\bmod3$ |
|---|---|---|---|
| 0 | 0 | 0101 | 2 |
| 0 | 1 | 0100 | 1 |
| 1 | 0 | 1101 | 0 |
| 1 | 1 | 1100 | 2 |

## Place the word where both errors balance

Use the companion center construction with $Y=X/3$, $A=2^\delta$
and whichever of $\delta=0,1$ keeps both widths away from a power
boundary. Here choose
$$
 r=60+\left\lceil\max\{(\log_2 X)/10,7s/2\}\right\rceil,
 \qquad L=2^r.
$$
In the main range $L\asymp X^{1/10}$. The palindrome radius
$R=r-\delta$ is much smaller than the left width
$k=1+\lfloor\log_2\sqrt{Y/A}\rfloor$. Put the four chosen bits at
depths $R,R-1,R-2,R-3$ in the left half and reflect them. Then
$|t|=k-R+1$, whence $P\ll\sqrt X/L$. The leading 1 and terminal 0
are untouched. Therefore the apex reaches all vertices via the first
site and is reached from all via the last. These two sites and the apex
form a triangle disjoint from $C$. A beaten vertex of $C$, the last
site and the apex form a third meeting both.

The companion dyadic argument uses the innermost pair and a band whose
last depth is
$\lceil s/2\rceil+2+3(s-2)+48-1\le 7s/2+44$.
It fits strictly inside the fixed word with more than two sites to
spare. These controls never change $P,I,J$. Prescribe
$G(b)\equiv 3^{-1}(z-K)\pmod{2^s}$ by that argument.

Here edits go all the way to depth $R$. The exact complementary-bit
sum still holds. In the companion difference of squares, the sum is
$T+O(1/L)$ and the difference is $D+O(L)$ with
$D\ll X^{1/4}\sqrt L$. Including $K$ yields
$$
 |H-X|\ll\sqrt X/L+X^{1/4}L^{3/2}+L^2+\log X.
$$
The first two terms balance at $L\asymp X^{1/10}$, proving the claim.

**Extension.** The same proof works for
$(\log_2 X)/35<s\le c\log_2 X$ for any fixed $c<1/21$.
Here $L\asymp 2^{7s/2}$, giving
$|H-X|\ll X^{1/4}2^{21s/4}=o(\sqrt X)$.
The quotient bound grows above the balancing depth. At smaller
depths the bound $O(X^{2/5}/2^s)$ decreases as the modulus grows.

## FINITE-EXACT control

Run `python3 04-computation/experiments/chan_pak_internal_triangle_quotient.py`.
It constructs each directed adjacency matrix and checks the formula by
subset path DP for all 769 choices of $t,w$ with $t$ beginning in 1,
$w$ ending in 0 and $4\le |t10w|\le 10$. Every internal placement
counts separately. The proof covers all nonempty $t,w$.
