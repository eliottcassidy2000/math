# Chan–Pak | Two recursions, a mixed triangle and the integer quotient

**PROVED here.** Write H for the number of directed Hamiltonian paths. Fix
$0<c<1/35$. For every sufficiently large real $X$, every integer
$2\le s\le c\log_2 X$, and every odd $z$, a strongly connected tournament
on $O(\log X)$ vertices has two disjoint directed triangles, a further
triangle meeting both of them, and
$$
 H\equiv z\pmod{2^s},\qquad H\equiv 2\pmod3,\qquad
 |H-X|\ll X^{1/3}2^{7s/3}.
$$
The class 1 modulo 3 is also available when for some $\delta=0,1$,
$\{\log_2\sqrt{X/(3\cdot 2^\delta)}\}$ lies in a fixed closed subinterval
of $(0,\log_2(5/4))$. This latter assertion has a phase restriction.

Thus for an odd target $X=23+2n$, choosing $z=X$ makes
$J=(H-X)/2^s$ an **integer** with $|J|\ll X^{1/3}2^{4s/3}$.
When the classes modulo 3 agree we also have $3\mid J$.
**OPEN** is forcing $J=0$. For example at $X\equiv1\pmod3$ the
unrestricted construction actually forces $J\ne0$.

## Which operation doubles?

[S547o](../07-reflections/the-line-and-the-trees-why-N-has-plus2-and-times2-the-adelic-treebolic-geometry-s547o.md)
and [HYP-3004](../05-knowledge/hypotheses/HYP-3004-dichotomy-recursion-mode-atlas.md)
supply the distinction between dyadic depth and the odd successor line.
The [S232 calculations](../05-knowledge/results/gn_mode_ab_recursion_s232.out)
use one-site and two-site spine peels.
[THM-291](../01-canon/theorems/THM-291-mode-b-multilinear-recursion.md)
gives $2n-1$ free chords in the fixed-spine two-site extension.
[THM-793](../01-canon/theorems/THM-793-mode-b-line-tower.md) keeps both
legs and the apex. For an interior cut the seam matters as in
[THM-830](../01-canon/theorems/THM-830-b3-deletion-deck-mirror-current-calculus.md).
Here we use two mirror sites on a transitive spine with one exceptional
vertex. We make no identification of all the free chords with these sites.

For binary $w$, let $G(w)$ count paths on a transitive spine with apex
$v$ beating exactly the 1 sites. With $w_1^*=2$ and
$w_d^*=2^{d-1}$ for $d\ge2$,
$$
 G(w)=1+\sum_{i<j}w_i(1-w_j)w^*_{j-i}.
$$
Indeed each nonempty odd-cycle packing contains just one cycle through
$v$, with first site a win, last site a loss, and an even subset between.
Each cycle has weight 2 by the [odd-cycle packing identity](chan-pak-disjoint-triangle-cost.md).
Appending $b$ to a prefix of binary value $P$ sends
$$
 (P,G)\mapsto(2P+b,G+(1-b)(P+[P\text{ odd}])).
$$
The address doubles. The count stays odd. The
[bounded arc difference](chan-pak-bounded-flips-for-integer-differences.md)
can step by two while its common summand persists.
Our positive route controls the full count by combining the
[carry center](../05-knowledge/results/chanpak_one_apex_exact_carry_center_difference_20261210.md),
[joint approximation](../05-knowledge/results/chanpak_one_apex_joint_subsquare_root_gap_and_dyadic_residue_20261210.md)
and [Fourier blocks](../05-knowledge/results/tournament_one_apex_linear_dyadic_local_law_block_orthogonality_20261210.md)
with an exact mixed-cycle correction and a short final Fourier block.

## The correction in the ordinary tournament

Put a directed triangle $C$ before a transitive tail $w$ with all edges
from $C$ to the tail. Let $v$ beat $j=1,2$ vertices of $C$, with tail
contacts given by $w$. Write $V$ for the binary value of its reversed
complement and $I$ for the indicator of first bit 0. Then
$$
 H=3G(w)+2+j(3V+I).
$$
Indeed $C$ with $v$ contributes 5 from the empty packing and two triangles.
A pure tail cycle through $v$ contributes with multiplier 3 for the unused
$C$, giving $3(G(w)-1)$. A mixed cycle starts after $v$ at a beaten
vertex of $C$. There is one path there of each vertex length 1, 2, 3
for each such start. The remaining vertices of $C$ support no cycle.
For a last loss at tail site $i>1$ half of the $2^{i-1}$ subsets before
it give the required parity for each length. Including weight 2 gives
$3\cdot2^{i-1}$ per start. At $i=1$ two lengths work and give 4.

For an address $b$ starting in 1 and ending in 0 of length at least 3,
$G(1w)=G(w)+V+I$ and $G(10w)=G(w)+2V+2$. Thus
$$
 H=3G(b)+K.
$$

| Beginning of $b$ | Delete to get $w$ | $j$ | $K$ |
|---|---|---|---|
| 11 | 1 | 1 | 2 |
| 101 | 10 | 2 | $-4$ |
| 100 | 10 | 2 | $-2$ |

This formula includes every mixed cycle. The last loss and a beaten
vertex of $C$ give a triangle through $v$. Every vertex reaches $v$
and $v$ reaches every vertex. Pinning an interior 10 gives a second
triangle disjoint from $C$ through $v$, meeting the mixed triangle at $v$.

## Center and mirror widths

Put $Y=X/3$, $A=2^\delta$. Choose $\delta=0,1$ so that
$\theta=\{\log_2\sqrt{Y/A}\}$ lies in $[0.38,0.94]$, possible since
the phases differ by a half. Thus $2^\theta$ stays strictly between
$5/4$ and 2. For the conditional class 1 assertion use instead the
stated subinterval and $1<2^\theta<5/4$.
Put $k=1+\lfloor\log_2\sqrt{Y/A}\rfloor$. Take
$$
 L=2^r\asymp X^{1/6}2^{-7s/3},\qquad
 T=L(\lfloor 2\sqrt{AY}/L\rfloor+1),\qquad D=\sqrt{T^2-4AY}.
$$
Choose $U$ nearest $(T-1+D)/(2A)$ and $V=T-1-AU$.
Then $D\ll X^{1/4}\sqrt L$, $U\sim\sqrt{Y/A}$,
$V\sim\sqrt{AY}$. They have widths $k,k+\delta$. Let $b$ be the bits
of $U$ followed by the reversed complement of $V$. Its leading prefix
belongs to the appropriate class in the table, with room to spare.

Write $f(M)$ for the reversed complement value divided by two to the
width of $M$. Set $x=U+f(V), y=V+f(U)$. Their product is the product
of the binary values of $b$ and its reversed complement divided by
$2^{|b|}$. Expanding gives $G(b)=xy+O(|b|)$ since the reversed-order
weights sum geometrically per site, and the adjacent bonuses cost
at most one per site.

The last $r$ bits of $AU$ and $V$ complement one another exactly.
The address has a palindrome of radius $r-\delta$ with an extra central
0 when $\delta=1$. Reversing those bits gives $Af(V)+f(U)=1+O(1/L)$.
Changing mirrored pairs of bits up to depth $h$ from the seam (innermost
pair at depth 1) preserves $AU+V=T-1$ exactly and costs $O(2^h)$ on
each integer. Hence
$$
 Ax+y=T+O(1/L),\qquad Ax-y=D+O(2^h).
$$
For $h\le 7s/2+O(1)$, using $4Axy=(Ax+y)^2-(Ax-y)^2$ bounds the error by
$$
 |H-X|\ll \sqrt X/L+X^{1/4}\sqrt L\,2^{7s/2}+2^{7s}+\log X
 \ll X^{1/3}2^{7s/3}.
$$
The margin $r-h\ge (1-35c)\log_2 X/6-O(1)$ tends to infinity.
The leading prefix and correction are unchanged.

## All the odd residues in that width

Set $a=s-2$, $p=\lceil s/2\rceil+2$, $m=3a+48$. Free the pairs at depths
$p,\ldots,p+m-1$. Pin a 10 on the left immediately outside that band,
and optionally any other fixed finite word and its mirror there. This
admits every fixed finite Zeckendorf pattern, without asserting a global
run bound. All these depths are at most $7s/2+O(1)$.

Modulo 4 only gaps 1 and 2 in $G$ matter. At either gap the count of
inversions modulo 2 on the mirrored neighborhood changes with the
innermost pair precisely when the gap equals that pair's separation.
Indeed the linear terms from the two sites cancel, and reflected quadratic
terms cancel except the pair's own product, which is its common bit.
The same argument gives no change for deeper pairs. Thus the inner pair
sets $G$ modulo 4, and for $a=0$ we are done.

Subtract the zero-band baseline and divide by 4. Opposite bands are
separated by at least $s+1$, so cross interactions disappear modulo
$2^s$ before division. The two reflected contributions at distance $d$
give mixed coefficient $-w_d^*/2=-2^{\max(0,d-2)}$ modulo $2^a$ after
division. Linear terms may be arbitrary integers.

For a nontrivial frequency of exact conductor $2^t$, write
$m+1=q(t+1)+u$, $0\le u\le t$. Use $q$ full blocks of $t$ consecutive
variables and, if $u>0$, a final block of $u$ variables, with one
separator between successive blocks. Condition on separators. Only
neighboring blocks interact. Between a full left block and the next
block of length $l=t$ or $u$, zero-based indices $i,j$ give coefficient
$-2^{t-1-i}2^j$. Thus the kernel is a Fourier matrix with the left
binary order reversed relative to the right, restricted to $2^l$
columns. Its norm on normalized counting $L^2$ spaces is $2^{-l/2}$
by orthogonality, unchanged by an odd frequency multiplier. Unary
block phases have norm one. Contraction between constant end vectors
bounds the normalized character average by $2^{-E/2}$ with
$$
 E=(q-1)t+u=m+1-q-t.
$$
For $2t<a$, $q\ge6$, so $E\ge5t$. For $2t\ge a$, $q\le30$ and
$E\ge3a+19-t$. Summing with multiplicity $2^{t-1}$ gives less than
$\sum_{t\ge1}2^{-1-3t/2}+\sum_{j\ge0}2^{-10.5-3j/2}<1$.
Fourier inversion gives positive mass at every residue after division.
Choosing $G\equiv3^{-1}(z-K)\pmod{2^s}$ proves the theorem.

## FINITE-EXACT controls

Run `python3 04-computation/experiments/chan_pak_two_recursions_and_exact_counts.py`.
The checker compares the correction against subset path DP for all 254
endpoint-guarded addresses of lengths 3 through 9. It checks both seams,
both inner phases and all folded residues through $2^8$, the block bounds
through $a=450$, and 8192 integer-center examples at $s=5$ using four
targets, both aspect ratios and shorter trial bands. The finite bands
are tests only. The proof uses the longer stated width.
