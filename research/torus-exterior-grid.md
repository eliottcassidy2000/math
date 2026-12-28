# How far exterior changes escape the subdivision

**PROVED with FINITE-EXACT inputs.** In the
[corrected bridge](torus-port-bridge.md), changing the exterior
really does give physical points strictly between consecutive grid marks.
At the square modulus, a universal exchange with this effect has span
19 wrapped sites and uses at most 168 arc flips. At the growing modulus,
the first escape from a refined grid has sharp order
$\Theta(\sqrt{\log p})$ in the length of the contiguous region opened.
Opening even the whole wrapped run still leaves a power-saving upper
bound on the fraction of the old partners that can hit exactly, with the
remaining transitive suffix as specified below.

**OPEN.** None of these upper bounds excludes a single successful
partner for every prime. None gives that hit either. The starting
mechanism is the [ordinal selector](../05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/ORDINAL_SELECTOR.md).
The fixed-middle obstruction leaves out the common tail.
Its complementary-end coordinate and its binary reversal are both
needed below.

Throughout use the **compensated** version of the bridge unless
specified. The raw leading change has $\Delta E=104284$. Use
14 fewer high neutral letters in the upper branch, leaving effective
$\Delta E=104284-28=104256$. The raw part costs at most 12 flips.
The additional corrections raise the upper bound across the two
branches to 54. Changes among wrapped letters below need no such
correction.

## 1. A universal change of exterior

Use the notation of the [bridge](torus-port-bridge.md). A right body
is attached to the 29-seed and has paired first and second registers
$b'=29g+62P-13E$ and $V=49f+13(g+Q_*)$. In the body a wrapped
switch $B_0,B_1$ shares $g=G=65$, $f=L=999424$, $Q_*=R=30420$
and both full-path boundary registers. The change from zero to one
gives $\Delta P=222336$, $\Delta E=215504$. Write
$K=189\cdot1597^2$ and $M=K/9$.

For two strings on $s$ consecutive sites let $\epsilon_i$ be the new
bit minus the old bit, numbered from zero. Write $A$ for the common
prefix and $U$ for the common tail. Set

$$
 Z_*(U)=(L-G)V_U+13(G+R-L)g_U,\qquad
 C=(L-G)\Delta E+(G+R-L)\Delta P=-64159568 .
$$

The free register $V$ stays fixed exactly. The first-register change
satisfies

$$
 (L-G)\Delta b'=g_A\left(
 \Delta P\,Z_*(U)\sum_{i=0}^{s-1}\epsilon_iG^iL^{s-1-i}
 -13C g_U G^{s-1}\sum_{i=0}^{s-1}\epsilon_i
 \right).                                                    \tag{1}
$$

Indeed $Z_*(BU)=LZ_*(U)$, and a single change contributes
$g_A G^i(\Delta P\, V_{\rm tail}-13\Delta E\,g_{\rm tail})$
for the tail after that site. The contributions are independent of
all other switch choices. Substitution gives (1).

For $s<K$ the **necessary and sufficient** conditions for the change
to vanish modulo $K$ for every surrounding word are

$$
 \sum_i\epsilon_i=0,\qquad
 \sum_i\epsilon_i(65/999424)^i\equiv0\pmod{M}.               \tag{2}
$$

For necessity take the empty prefix and the two possible singletons
as tails. Their $V_U$ readings differ by 13 with $g_U=1$ in both cases.
Subtract (1) and use
$\gcd(13GL(L-G)C,K)=1$ and $\gcd(\Delta P,K)=9$.
This gives the second condition, then $K\mid\sum\epsilon_i$,
which implies the first. Sufficiency follows from (1).
The physical first registers are odd, so congruence also holds
modulo $2K$.

**FINITE-EXACT.** The shortest nonzero universal exchange has $s=19$.
Its signed changes, unique up to negation in this window, are

$$
 (1,-1,0,-1,1,-1,0,-1,1,-1,-1,0,-1,0,1,1,0,1,1).
$$

The [replay](../04-computation/experiments/torus_exterior_grid.py)
meets the $3^9$ left signatures with the negatives of the $3^{10}$
right signatures in $\mathbb Z\times\mathbb Z/M$. The only matches
are zero and these two signs. Zero-padding would preserve any shorter
match. Fourteen sites differ, and the two added wrapper singletons
preserve the 12-comparison certificate on each changed site, giving
the budget $14\cdot12=168$. A particular prescribed tail can have
shorter coincidences. This minimum concerns universality, without any
optimality claim for the number of flips.

Put the exchange immediately after the **first** wrapped site, keeping
that site common. Start with its two alternatives and make identical
later corrections using the bridge's neutral count and 30 correction
pairs at modulus $K$. The left $42DQ^i$ swaps and moving root remain
unchanged. In the right data the correction coefficients from (1)
are also identical for the two alternatives. Both lower boards and
both upper boards therefore retain the prescribed congruence. The
comparison between lower and upper boards uses the compensated
switch with its leading change killed modulo $K$, as in the bridge.
This assertion uses the square-modulus lift of the first register.
For its growing-modulus version the next section replaces the 19 sites.

Here is why the result lies inside a grid interval. For the fixed
exterior let $b_-$ and $b_+$ be the low and high readings with the
same wrapped choices and prescribed neutral compensation. Their difference $D_0$ is independent of wrapped choices,
by the compensated switch formula of the bridge. In units $FT/V$ it is
$111168+o(1)$, where $F=249856$ and $T$ is the initial prefix scale.
Two low readings sharing the first wrapped site differ in those units
by at most $G^2/L+o(1)$, since the remaining normalized slope is in
$[0,1]$. They are distinct by separation at the first differing switch.
Since $18432G^2<111168L$, ordering the low readings gives a physical
point in $(b_-,b_-+D_0/18432)$ starting from the lesser one. This
escapes the grid even after the refinement below. Both low readings
are still below the desired $b$.

## 2. A sharp growth threshold for a contiguous replacement

Return to $P_*=1597^{\lfloor\gamma\sqrt{\log p}\rfloor}$,
$K_p=189P_*$ from the bridge. Start with any of its matched low and
high witnesses at this precision. Open the raw switch and the next
$k$ wrapped switches as a **single** block $X$. Keep everything
outside fixed at the **lower** witness, including its neutral settings. Allow any tagged tournament $Y$ in place of $X$ by
ordinal composition, even of different order. Retain $V$ and the
congruence of the first register modulo $2K_p$. For
$1\le k\le\lfloor(\log_L P_*)/3\rfloor$ every new first register
lies in

$$
                    b_-+\frac{D_0}{18432}\mathbb Z.             \tag{3}
$$

This improves the description of the required reach. The earlier
576-subdivision was the $k=0$ case. The extra factor after allowing
wrapped letters is at most 32, no matter how many are included in
this growing range.

**Proof.** The old block has $f_X=F L^k$, $g_X=G^{k+1}$ and the same
$Q_{*,X}$ for both raw choices. Since $49f\le V\le62f$,
$f_Y\le62f_X/49$. Write $U$ for the fixed tail after $X$ and $Q_0$
for the prefix's complementary-end register. Equality of $V$ gives

$$
 0=T(f_Y-f_X)(V_U-13g_U)
 +13 g_U\big((1+Q_0)(g_Y-g_X)+T(Q_{*,Y}-Q_{*,X})\big).
$$

The suffix of singletons gives $V_U/g_U\gg p^{1/2}$ for this range,
since $2^s\asymp p^{1/2+\delta/4}$ for its length $s$.
Meanwhile $f_X=p^{o(1)}$. Thus $f_Y=f_X$ by integrality. The prefix
begins tagged, hence $1+Q_0$ is odd. As $f_X=o(T)$, reducing modulo
$T$ gives $g_Y=g_X$ and hence $Q_{*,Y}=Q_{*,X}$.

Relative to the lower block let the change in $(P,E+S_*)$ be $(a,b_0)$.
Its exact first-register change is $a V_U-13b_0 g_U$, since the
prefix ends untagged and the tail starts with a tagged singleton.
The change from low to high also has this linear form with effective
coefficients $576(A_k,B_k)$ where

$$
 A_k=193L^k,\quad B_k=181G^k+193(L-G-R)\frac{L^k-G^k}{L-G}.
$$

Indeed within $X$, the raw $\Delta E=104284$ is multiplied by
$G^k$. In the tail the neutral correction contributes $+13g_U\cdot
28G^k$ to the first register, so the effective coefficient uses
$104256G^k$ instead. The additional term in the second coordinate
after dividing by 576 is $193$ times
the complementary split count $f-g-Q_*$ of the $k$ sites. Both
changes are zero modulo $P_*$ in the first register. Eliminating
$V_U$ yields $B_k a-A_k b_0=0\bmod P_*$, since $13g_U$ and 576
are units there. Its absolute value is $O(L^{2k})=o(P_*)$.
The determinant therefore vanishes over the integers.

At $k\ge1$, $\gcd(A_k,B_k)=32$. Indeed 193 is coprime to $B_k$,
and
$$
 (L-G)B_k=193(L-G-R)L^k-6121248 G^k .
$$
Here $L=2^{14}61$ is coprime to $G(L-G)$ and $6121248$ has
2-adic valuation five and is a unit at 61. Thus $(a,b_0)$ is an
integral multiple of $(A_k,B_k)/32$, proving (3).

For the **uncompensated** bridge at its corresponding precision,
the same argument instead gives a grid of denominator four for
every such $k$. Use $4$ in place of $576$ and $(27792,26071)$
in place of $(193,181)$. The constant $-6121248$ becomes
$-874464199$, a unit modulo $L$. Also
$\gcd(27792,26071G)=1$, proving the primitive direction stays
primitive. Only divisibility modulo $P_*$ was needed.

**Matching upper bound on reach.** In the same constructive family
reserve the first wrapped site fixed, then take
$s'=\lceil2\log_2 K_p\rceil$ consecutive wrapped sites free. This
fits since the available number is proportional to $\log p$.
Among their $2^{s'}$ choices at least $K_p$ different words share a
common first-register residue modulo $K_p$. Differences within this
set persist under the **same** subsequent neutral and paired corrections.
Indeed these changes have no effect on $g$, $Q_*$ or $f$ anywhere
in the tail to the right of any of these sites. Nor do earlier
wrapped choices affect $g$ before a correction. Make the usual
corrections on one word to obtain the prescribed residue on all of
them and on both branches using the compensated neutral settings. The first-switch separation and
the bound in §1 now put the whole low cluster in a single grid
interval of (3), with the smallest low reading as the left endpoint.
Each other member escapes (3) when the region opened reaches through
these $s'$ sites. Thus the least required length for **some** escape
in the construction is of order $\log K_p$. This measures length of
the opened initial segment. The minimum number of flips is separate.

## 3. Replacing the entire wrapped run

Here the multiplicity of possible replacements could exceed the
growing modulus. We use the exact integer target and the binary
suffix instead. Use all the arithmetic partners from the selection
in the [bridge](torus-port-bridge.md#producing-the-exact-second-register),
retaining **all** admissible suffixes for each lift and prefix.
Fix any prime, left port, lift and prefix of that construction,
with $p$ sufficiently large. Write

$$
 \tau=\lfloor(\delta/8)\log_2 p\rfloor,\quad w=2^\tau.
$$

Allow the following simultaneous changes in the right body.

* Retag the initial $\log_2 T$ singletons arbitrarily.
* Replace everything after that prefix through the raw block, the
  **whole** wrapped run, all neutral sites, the calibration guards
  and even the first $\tau$ suffix singletons by an arbitrary tagged
  tournament of any order.
* Retain the last $s-\tau$ singletons and their tags. Alternatively,
  one may retag these too if the full $f$ product stays fixed.

Keep the paired attachment rule. The fraction of the selected partners
for which any such replacement hits $(b,V)$ exactly is at most

$$
                          O(p^{-\delta/16+o(1)}).               \tag{4}
$$

This counts arithmetic partners admitting a hit, with no upper bound
needed on how many witnesses an individual partner may have.
Even the individual left port and prefix can be chosen adversarially.
The fraction concerns the full suffix progression and cannot be
applied after arbitrarily thinning it.

**Normalization.** Split the suffix parameter as $z=j+wz'$, with
$0\le j<w$, and let $S=2^{s-\tau}$. The last singletons have
$Q_*=z'$ and normalized $P/f$ equal to
$t(z')=1-(1+R_{s-\tau}(z'))/S$, where $R$ reverses bits. Write
$d,g_0$ for the original $f,g$ of the middle region. Then

$$
 d=F L^r976^n272^u w\asymp p^{3\delta/8},
 \qquad g_0=65^{1+r+n}23^u\ll p^{\delta/8}.
$$

Here $65^3<L$, $65^3<976^2$, and $u$ is bounded.
For a proposed replacement $Y$, denote the new prefix readings by
$I',Q'_0$. Its full free register is

$$
 V=T f_Y(49S+13z')+13\big((1+Q'_0)g_Y+T Q_{*,Y}\big).           \tag{5}
$$

The parenthesis is between 1 and $Tf_Y$, by $g+Q_*\le f$
on the concatenation before the last singletons. Thus if the
last tags are fixed, equality of $V$ forces $f_Y=d$. In fact
$f_Y\ll d$ from the original box and $d=o(S)$, so a difference
of one cannot be cancelled. If the full product is fixed instead,
$f_Y=d$ already, and the same bound on the parenthesis means two
distinct final $z'$ are impossible. Thus (5) covers both cases.

**A uniform slope bound for arbitrary replacements.** For a tagged
block $A$ set $\mathcal D_A=P_A-E_A-P_AQ_{*,A}/f_A$. The ordinal
formula directly gives
$$
 \mathcal D_{AB}=g_B\mathcal D_A+g_A\mathcal D_B
   -S_{*,A}(g_B-T_{*,B})
   -g_Ag_B(Q_{*,A}/f_A)(P_B/f_B).
$$
We have $|\mathcal D_Y|\le3d$. The singleton rule and
$g=1$ on singletons then give
$|\mathcal D_{\rm full}|\ll d\log p$.
Since $b'-(P/f)V=29g-13gP/f+13\mathcal D$, any hit must satisfy
$$
 d(Ty-I')=P_Y+g_Y t(z')+O(Td^2\log p/Z),\qquad y=b/V.
$$
The error is $O(p^{-1/3})$ since $\delta<.01$. After division by
$d$ the principal term lies in $[0,1]$, using $P_Y\le d-g_Y$.
Our target has $Ty-I\in(.40,.50)$, so $I'=I$. This fixes every
prefix tag and makes $1+Q'_0$ odd. Now (5) forces $g_Y=g_0\bmod T$,
and in fact $g_Y=g_0$ since $d=o(T)$. We have arrived at the
single necessary condition
$$
 \left\|d(Ty-I)-g_0 t(z')\right\|_{\mathbb R/\mathbb Z}
                    \ll p^{-1/3}.                              \tag{6}
$$
No register of the unknown replacement appears in (6).

**Counting the remaining suffixes.** Before fixing $j$ the suffixes
are one arithmetic progression of odd step $aK_p$ in an interval
of length $\asymp Z/(T f_0)$, where $f_0=Td/w$.
After fixing $j$ the $z'$ again have step $aK_p$, with
$$
             N\asymp Z/(T f_0 w a K_p)=p^{5\delta/8-o(1)}
$$
terms. In $B$ consecutive terms the first part $d(Ty-I)$ of (6)
varies by $O(dB/N)$, since $y=(p/V-2c)/a$, $V\asymp Z$ and the
whole interval has $V$ length $O(Z/T)$. Choose $B$ the largest
power of two at most $p^{3\delta/16}$. On each full block the low
$\log_2 B$ bits of $z'$ visit every pattern by oddness of the step.
Consequently $t(z')$ occupies each half-open interval of length
$1/B$ in the uniform partition once. For a fixed real $x$,
$\|g_0 t-x\|\le\epsilon$ cuts out at most $g_0+1$ intervals of total
length $2\epsilon$ in $[0,1)$ for $\epsilon<1/2$. With
$\epsilon=O(p^{-1/3}+dB/N)$ this bounds the fraction in (6),
including the incomplete final block, by
$$
 \ll p^{-1/3}+dB/N+g_0/B+B/N \ll p^{-\delta/16+o(1)} .
$$
This is uniform in $j$, proving (4).

The actual denominator and long reversed suffix jointly impose the
restriction. The old 576 grid alone misses it. A hit might still
occur on the exceptional progressions, or through changing the
attachment, or by changing the far suffix and the total $f$
simultaneously. To test a candidate using only a small fraction of
the original suffix information, (6) supplies a direct filter.

## Reproduction

Run `python3 -B 04-computation/experiments/torus_exterior_grid.py`
and compare the [recorded output](../04-computation/experiments/torus_exterior_grid.txt).
The finite work uses selector identities, residue signatures and
bit reversals. It computes no tournament node heights. The asymptotic
statements follow from the proofs above.
