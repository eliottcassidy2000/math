# A common physical second register on both sides of the prescribed answer

**CORRECTED after b57ccb2ffc.** The former twelve-flip assertion
at the full modulus and its 576-grid derivation are **SUPERSEDED**.
The old replay dropped the first complementary start of a nonempty
singleton word. The genuine twelve-flip version uses modulus $2K_p/27$
and grid 4. The 576-grid version with modulus $2K_p$ uses fourteen
additional neutral edits and at most 54 flips. The two constructions
use different prefix prescriptions. See the [correction ledger](../01-canon/MISTAKES.md).

**PROVED with FINITE-EXACT inputs.** The equation for a one-arc join
of rooted ports is $ab+2cV=p$. A physical port records the ordinary
height and the height with every entrance into the mark permitted.
Paired means there is another tournament with both registers multiplied
by seven. We improve the [moving-root construction](torus-vector-fano.md#5-expose-a-new-root-after-the-swap)
by synchronizing **exactly** the second register of each arithmetic
right partner with that of many actual paired right ports, below and
above it. There is still a scalar gap.

**OPEN.** This does not prove the zero of that scalar or
[Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).
The [companion metagraph test](torus-flip-filters.md) detects the missing
intersection by rank alone. The [obstructions to physical averages](torus-register-gaps.md)
rule out simply rounding an integral barycentre. The
[all-word deficit](torus-all-word-prime-deficit.md) is a separate
warning against stopping after modular surjectivity. We use the
discarded end-of-first-path coordinate $Q_*$ from the
[ordinal selectors](../05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/ORDINAL_SELECTOR.md)
to change a slope without changing a single unit of the second register.

## What changing the exterior achieves

The identity $ab+2cV=p$ is imposed on the arithmetic target. To
realize it with the paired left port, it suffices to construct **one**
right tournament at $(b,V)$. The results below use different
quantifiers, so their conclusions cannot be combined at an arbitrary
fixed partner.

| What is fixed in advance | What is proved |
|---|---|
| Three exterior layouts | [Six exact prime examples](torus-exterior-hits.md) with zero common error. Three lie between marks 300 and 301 of the raw bracket subdivided into 576 equal parts. Two pairs differ by one eighth-block swap. The prime values are outputs. |
| Any sufficiently large prime, with the ternary address | [Growing nesting depth at one integer V](torus-changing-tail.md). Each new bracket is inside the preceding geometric gap between marks 268 and 269 of 576. The final first-register error is $p^{1/2+o(1)}$. |
| Also a binary subinterval of the old gap | [A second bracket there](torus-exterior-address.md), using a factor $1+2^t$ to change the bits after the prefix. A further polynomial modulus can be imposed on one side. |
| A specified initial switch string | [Simultaneous 5-adic and 13-adic targeting](torus-saturated-errors.md). The error differences have overall gcd one, even though their residues have restricted support. |
| A bounded portion of the exterior | [The extended grid and a suffix restriction](torus-exterior-grid.md) show why this may leave too few possibilities. |

The exact examples only address the first row. The other rows do
not give a uniform zero.

### Simultaneous precision after changing the exterior

The [shared-prefix construction](torus-curved-prefix.md) makes both
errors at every depth divisible by the same polynomial-size power of
65. Curvature in the final choice of binary word gives a first-register
error below the square-root scale by a fixed power. Its
[finite examples](torus-curved-prefix.md#8-exact-zeros-and-a-sharp-one-unit-miss)
include a 359-digit prime with minimum $|e|=65^8$ on a specified
family, alongside an exact prime hit with the same $V$ and left port.

Three complementary statements keep the choices separate.

* The [joint address theorem](torus-joint-addresses.md) prescribes
  independent error residues at many levels before selecting $V$.
* The [65-letter construction](torus-full-digits.md) has all lifts on
  one fixed $V$. The target's real location still depends on the chosen word.
* The [moving suffix estimate](torus-moving-suffix.md) bounds the
  fraction of good partners in the older long progressions, even
  if both the core and the last binary word can change.

## Statement

Put $m=1597^2$, $K=27\cdot7\cdot m$ and
$K_p=189\cdot1597^{\lfloor\gamma\sqrt{\log p}\rfloor}$.
There are absolute
$\gamma,\delta,\nu,c_0>0$ with the following properties for **every**
sufficiently large prime $p$. Prescribe $8\le j\le c_0\log p$ and
any normalized ternary address modulo $3^j$ extending 23 modulo 27.
There is a common short return word at that address. With $Z$ the
power of two in $[100p^{1/2+\delta},200p^{1/2+\delta})$ and
$T=2^{\lfloor(\delta/2)\log_2 p\rfloor}$ there are more than
$p^{.629}$ distinct primitive paired left ports $(a,c)$ of size
$\asymp p/Z$ after that word and the final moving root.

For **each** such port there are $\gg p^{\delta}$ different
primitive arithmetic partners $(b,V)$, disjoint across left ports, with

$$
 ab+2cV=p,\quad 7ab+14cV=7p,\quad
 b\equiv V\equiv1\bmod m,\quad
 b\equiv1\bmod27,\quad b+4V\equiv5\bmod7 .
$$

They have $54Z<V<57Z$, $V$ odd, $V\equiv62Z\bmod13$,
$.50<b/V<.53$, and the seven-input double Fano presentation of
[the vector theorem](torus-vector-fano.md) with weights $(3,1,1,1,1,1,1)/9$.
For each such partner, on **each** side there are at least $p^\nu$
distinct first registers $b'$ with

$$
 (b',V)\text{ physically paired},\qquad b'\equiv b\bmod 2K_p,\qquad
 0<|b'-b|\ll Z/T .
$$

The paired right boards can be strong, on a common number of vertices
within each lane for this partner. The witnesses include a matching
of at least $p^\nu$ lower and upper ports at **flip distance at
most 54**, with the same mark. Alternatively, with $K_p/27$ in
place of $K_p$ in the first-register congruence and error formula,
one obtains distance at most **twelve**. The restrictions on the
arithmetic target $(b,V)$ are unchanged. Each is itself the centre of a
physical Fano tree of depth $\gg\log p$ at this same $V$ in the
unscaled lane. Consequently the corresponding joined heights are
$p+2aK_p e$ and $7p+14aK_p e$ for the **same** signed integer
$e=(b'-b)/(2K_p)$. The relative error is $O(p^{-\delta/2})$.
This is a new, slightly unbalanced family. It makes no assertion
about *each* earlier partner at the original square-root scale.

## A switch that fixes the free register

Use the [selector identities and paired attachment (7)](torus-vector-fano.md#4-realizing-the-centers-by-paired-tournaments).
For a tagged body write $g,f,P,Q_*$ for the ordinary, two-part,
tagged-start and complementary-end registers in that order. Under
ordinal concatenation $AB$, $g,f$ multiply and

$$
 P_{AB}=P_A f_B+g_A P_B,\qquad Q_{*,AB}=Q_{*,A}g_B+f_A Q_{*,B}.
$$

The 29-seed attachment and its partner give

$$
 V=49f+13(g+Q_*),\qquad b'/V=P/f+O(lg/f)
$$

for a word of $l$ letters in a fixed finite alphabet. For $s$ singletons
write $U_s(z)$ for the tags giving $Q_*=z$. Then $P=2^s-1-R_s(z)$
with $R_s$ bit reversal. Let $C$ be the certified 65 letter
$(g,f,P,Q_*)=(65,976,206,570)$ and $C^+$ its fully tagged version,
so $P=911,Q_*=0$ for the latter. Use

$$
 W_0=C U_8(15),\qquad W_1=U_8(234) C^+ .
$$

The choice comes from $570+976\cdot15=65\cdot234=15210$
for the indicated layout and first suffix. Both have $(g,f)=(65,F)$
with $F=976\cdot256$. Their $P$ values are $206\cdot256+65\cdot15$
and $168\cdot976+911$. Consequently their possible **continued**
slopes $P/f$ lie respectively in $(.21,.22)$ and $(.65,.67)$,
using $0\le P_{\rm tail}/f_{\rm tail}\le1$. This strict gap
and the common $Q_*$ persist under every common prefix, scaled in
slope by $g_{\rm pre}/f_{\rm pre}$. In particular the first differing
switch decides the order even for unrelated tails in the slope reading.

## Fixing the moving root first

Write $Q=25366448111847648$, $q=Q^j$, $x$ for the normalized
word, $A=1+4x$, $B=1+6x$. On the paired left input $(h,v)$
with residues (8) of the vector theorem put

$$
 H=Ah+2Bv,\quad D=2h+6v,\quad a=qD-H,\quad c=2H .
$$

A BA to AB swap at position $i$ adds $42DQ^i(-1,2)$ to $(a,c)$.
Since $D\equiv8$, $H\equiv3+16x\bmod m$, the
[eight-block square lift](torus-swap-lift.md) allows the choice

$$
 H\equiv (p-8q)/3\bmod m,\qquad a+2c\equiv p\bmod m .
$$

The division uses a unit. This sets up the *same* right residue
$(1,1)$ for every $p$, even if $1597\mid a$. The
[larger simultaneous lift](torus-ramanujan-scales.md) gives a
different optional control on the word, with its own restrictions
on higher ternary digits.

Let $\sigma>1.258$ be the fixed block exponent in the
[primitive construction](chan-pak-primitive-port-growth.md).
Choose $\delta>0$ so small that $\delta<.01$ and
$\sigma(1/2-2\delta)>.629$. Take $c_0$ so $q\le p^\delta$.
Apply the left calibration of §5 of the vector theorem with this
$Z$. The required scale there is $\asymp p/(Zq)$, hence grows
at least as a constant times $p^{1/2-2\delta}$. All its estimates
for slopes $.49\le y\le .53$ depend only on the relative tolerance
and on $A/q$. In particular $.84<a/c<.89$ and
$54Z<p/(ay+2c)<57Z$ throughout that interval. The distinctness
proof gives $(p/(Zq))^{\sigma-o(1)}>p^{.629}$ left pairs.
As there, $\gcd(a,2c)=1$, $13\nmid a$, $a,c$ are units modulo
three and $a\equiv1,c\equiv4\bmod7$.

We also need $17,61\nmid a$, meaning neither prime divides it.
In the left neutral counter the step of $h$ is a unit at both
primes, since $g$ of that body has prime support in $5,13,19,23$.
The register $v$ is already a unit at both primes by the guards.
In $a=(2q-A)h+(6q-2B)v$ the second coefficient equals
$3(2q-A)+1$. Thus at worst one residue of the counter is lost per
prime. The sieve there leaves a fraction at least $1/4-o(1)$
before these extra tests, and $1/17+1/61<1/4$. Its prescribed
moduli are coprime to both primes. This proves the same count
with the extra restrictions.

## Producing the exact second register

Enclose each $W_i$ between two fully tagged singletons to give $B_i$.
These now share their boundary registers for full paths, namely
$S_*=65$ and $T_*=0$. Their other data are

$$
 G=65,\quad L=4F=999424,\quad R=Q_*=30420,\quad
 P_0=607199,\quad P_1=829535 .
$$

Here $G,L$ are the common $g,f$. The two continued intervals
are inside $(.607,.608)$ and $(.830,.831)$. The extra boundary
conditions will allow many exchanges without interactions.

Begin the right body with $\log_2 T$ singletons giving $P=I$.
Fix the first ten tags to the high-first ten-bit expansion of 522
and the last tag to zero. Thus $.509<I/T<.511$ and $I$ is even.
We will choose the intervening bits below. Follow the prefix by

* one raw $W_0$ or $W_1$, deciding the side of the answer,
* $r=\lfloor(\delta/8)\log_L p\rfloor$ switches $B_i$,
* $n=\lfloor(\delta/8)\log_{976}p\rfloor$ neutral 65 letters with
  the two choices $E_*=40,42$ and identical other registers,
* a bounded even number $u$ of fully tagged $(23,272)$ guards,
* a suffix $U_s(z)$.

The product before the suffix is $f_0=T F L^r976^n272^u\asymp p^{3\delta/4}$.
Choose $u,s$ so $f=f_0 2^s$ satisfies $|f/Z-1|<.001$ and
$f\equiv Z\bmod13$. This is the same bounded calibration as on
the left. Indeed $272\equiv-1\bmod13$, all other factors are units,
and 2 has order 12. Fix $s\bmod12$, then the multiples of
$2\log_2 272$ modulo 12 have a finite sufficiently fine net by
irrationality. Here $2^s\asymp Z/f_0$ tends to infinity.

For the common prefix before this suffix set $w=(g+Q_{*,0})/f_0$.
It is independent of **all** switch and neutral choices and
$0<w\le1$. Then

$$
 V(z)=49f+13 f_0(z+w),\qquad 0\le z<2^s .
$$

These values cover $[54Z,57Z]$ up to the mesh $13 f_0$. They are
$62Z\bmod13$ and odd. Indeed the first singleton is tagged, so
$Q_*$ is even while $g$ is odd. Require

$$
 \frac{I+.40}{T}< y=\frac{p/V-2c}{a}<\frac{I+.50}{T}.
$$

The admissible $V$ interval lies strictly inside $[54Z,57Z]$
and has length $\asymp Z/T$ by the derivative of $p/(ay+2c)$.
Solve $ab+2cV=p$ in integers. All solutions have the form
$(b_0-2c t,V_0+a t)$. Modulo $m$ this parametrizes every solution
once as $t$ runs modulo $m$, by the primitive coefficient pair
(use a Bézout completion to a unimodular matrix). Thus $(1,1)$ is
available without dividing by $a$ there. Modulo 27 set $b=1$,
and modulo seven set $b+4V=5$. The coefficients of $t$ are units
in both tests. CRT gives one class of $t\bmod K$, hence a single
class of $V\bmod aK$. For large $p$, take all $K_p/K$ lifts of
this $t$ class modulo $K_p$. Each lift fixes $V\bmod aK_p$.

For each lift we will choose $\gg T/K_p$ prefixes in the section
on geometric translations, using only the prescribed $V\bmod K_p$.
For each such prefix the mesh $13f_0$ is coprime to $aK_p$, since
its prime factors lie in $2,13,17,61$. Thus
$\gg Z/(T f_0 a K_p)=p^{3\delta/4-o(1)}$ suffixes survive.
Different prefixes give disjoint $y$ intervals, and different lifts
give disjoint $V$ classes. The total per left port is therefore

$$
 \gg \frac{K_p}{K}\cdot\frac{T}{K_p}\cdot
 \frac{Z}{T f_0 a K_p}
 \gg p^{\delta}
$$

since $K_p=p^{o(1)}$. Every resulting $b$ is odd, $\gcd(b,V)=1$ since
the gcd divides $p$ and $0<V<p$, and the vector theorem applies
at scale $Z$. For any one right pair, $a$ is determined modulo
$2V$ and $0<a<2V$, so the partners for different left ports are disjoint.

## Matching the first register on both sides

On all right words the error in $b'/V=P/f+O(lg/f)$ is
$o(1/(TL^r))$, since $l=O(\log p)$, $g=65^{1+r+n}23^u$ and
$TL^rg\ll p^{7\delta/8}$. The first switch brackets $y$ strictly,
with distance at least $.06/T$ for large $p$. Each first difference
among the wrapped switches on one side at index $i$, numbered
from zero, has slope gap at least $.22(G/F)(G/L)^i/T$ before the approximation error. Thus
all switch strings stay distinct under **all**
neutral adjustments. For instance one can take
$\nu=\delta\log 2/(32\log L)$.

Increasing the number $J$ of neutral alternatives with $E_*=42$
by one changes $b'$ by $-26g/65$ and fixes $V$. This is the
[exact neutral step](torus-vector-fano.md#4-realizing-the-centers-by-paired-tournaments),
a unit modulo $K$ since $g$ has support in $5,13,23$. Use a common tail except for the indicated neutral correction. Keep $\lfloor r/3\rfloor$
wrapped switches entirely free, then arrange the remaining
switches in consecutive pairs $B_0 B_1$, leaving a spare fixed
switch if needed. For each such initial choice use
$n/3\le J\le2n/3$ giving $b'\equiv b\bmod189$ on the lower side.
The prefix and compensation below ensure this on the upper
side too. For the raw version the upper side is only asserted
to agree modulo seven at this step. We preserve
that congruence and achieve the growing power of 1597 by swapping
within the consecutive pairs. The distinct free prefixes give
at least $p^\nu$ different results per side.

## Geometric translations at fixed V

For any tail $U$ write $V_U=49f_U+13(g_U+Q_{*,U})$ and

$$
 Z_*(U)=(L-G)V_U+13(G+R-L)g_U .
$$

For either switch $B$, we have
$V_{BU}=L V_U+13(G+R-L)g_U$, hence $Z_*(BU)=LZ_*(U)$.
If $A_*$ precedes one switch and $U$ follows it, changing
$B_0$ to $B_1$ adds to the first register exactly

$$
 g_{A_*}\big((P_1-P_0)V_U-13g_U(E_1-E_0)\big).
$$

Indeed the [ordinal formula](../05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/ORDINAL_SELECTOR.md)
in $29g+62P-13E_*$ gives a change in $E_*$ of
$g_{A_*}(g_U\Delta E+\Delta P(f_U-g_U-Q_{*,U}))$.
The terms involving the boundary registers are unchanged.
Subtracting two such differences proves

$$
 B_0 B_1\longrightarrow B_1 B_0:
 \qquad \Delta b'=g_{A_*}(P_1-P_0)Z_*(U),\qquad\Delta V=0 ,
$$

with $U$ now following the pair. The unknown internal correction
has cancelled exactly. Changes in disjoint pairs add, and their
successive sizes have ratio $G^2/L^2$. This is a second geometric
sequence of translations, on the opposite side of the join from
the $42DQ^i$ swaps.

**Matching both branches by the same corrections.** Take $U$
to be the entire tail after the leading $W$ and write $Q_0$
for the complementary-end reading of the initial singleton prefix.
The **raw** change $W_0\to W_1$ has

$$
 \Delta P=111168,\quad \Delta E=154674-50390=104284,\quad
 \Delta b'=111168 V_U-13\cdot104284g_U.                 \tag{1}
$$

For clarity, the $E$ data follow by the same ordinal composition
from $C=(65,976,206,570,28,52,40)$ in order $(g,f,P,Q_*,S_*,T_*,E_*)$,
and $C^+=(65,976,911,0,65,0,846)$. A singleton with complementary
bit $z$ has data $(1,2,1-z,z,1-z,z,0)$. Although $T_*$ differs
between the leading switches, the last singleton of the prefix
is untagged, so $S_{\rm pre}=0$ kills precisely its contribution.
Both switches have $S_*=65$. Thus (1) is exact for every common tail.

**Correction and choice of versions.** In composing singletons
the full-path complementary start is that of the first singleton.
In particular $U_8(15)$ starts untagged. Thus the cross term
$S_C(1-T_{*,U_8(15)})$ is zero. The previous replay started with
a fictitious empty profile, replacing this term by 28. The corrected
wrapped $E$ readings are 588616 and 804120. Their difference
215504 still cancels in all adjacent pair exchanges.

In the raw case $111168$ is divisible by nine, while $104284$
and $13g_U$ are units modulo three. Thus (1) **never** vanishes
even modulo three on this family. One can impose it modulo
$K_p/27$ by prescribing $V_U\equiv13(104284/111168)g_U$ there,
using the prefix equation below. The numerator in the corresponding
$Z_*$ test is $(L-G)104284+(G+R-L)111168\equiv1200\bmod1597$,
a unit. The common corrections below can set the lower register
modulo $2K_p$ and hence both registers modulo $2K_p/27$.

For full matching take fourteen **fewer** neutral high-$E$ letters
on the upper side, so its counter is $J-14$. The resulting increase
is $14\cdot26g_U$. The new leading difference is exactly
$$
 111168 V_U-13\cdot104256g_U .                               \tag{1a}
$$
The common wrapped-site translations are unchanged, since neither
$g_U$ nor $V_U$ changes under neutral edits. Use the inner interval
$[n/3+14,2n/3]$ for the lower counter to retain both Fano margins.

Fix a lift of $t$ and hence $V\bmod K_p$ as above. To kill (1a)
modulo $K_p$, put $M_p=K_p/9$ and require

$$
 V_U\equiv 13\frac{104256/9}{111168/9}\,g_U\pmod {M_p}.
$$

The denominator is a unit since $\gcd(111168,189\cdot1597)=9$.
This congruence on the tail is achieved **by the prefix**, since

$$
 V=TF V_U+
 13\big(G(1+Q_0)+T\cdot15210-TF\big)g_U .
$$

Here $g_U=G^{r+n}23^u$ is fixed and $13Gg_U$ and $TF$ are units
modulo $M_p$. Solve for $Q_0$ in that modulus. Its allowed values
form a progression with step $2^{10}$ and $T/2^{11}$ terms, by
reversing the complemented prefix bits. Since $M_p=p^{o(1)}$,
$\gg T/K_p$ choices work independently of the suffix still to be
chosen. This justifies the earlier count without a circular choice.

Crucially, killing the leading change does **not** kill the later
exchanges. Modulo 1597,

$$
 (L-G)(104256/9)+(G+R-L)(111168/9)\equiv198.
$$

Thus $Z_*(U)$ is a unit there, by the displayed prescription for
$V_U$. Removing any number of wrapped switches from the front of
$U$ preserves this property since each removal divides $Z_*$ by
$L$. Also $P_1-P_0=222336$ is a unit there.

**Elementary coverage.** The ratio $G^2/L^2$ is a unit modulo
$K_p$. A run of $s$ consecutive pairs gives every subset-sum
residue of $1,G^2/L^2,\ldots,(G^2/L^2)^{s-1}$ modulo $K_p$
as soon as $s\ge C\log^2(2K_p)$ for an absolute constant $C$.
To see this, at any nontrivial character of reduced denominator
$d>1$, take the centred residues $a_i$ of its numerator times the
successive powers. They are nonzero, and

$$
 L^2 a_{i+1}\equiv G^2 a_i\bmod d .
$$

A run with $|a_i|<d/(L^2+G^2)$ forces integer equality throughout.
As $G<L$, this run has length $O(\log(2d))$. At every index outside
such runs the absolute characteristic factor of an independent
fair choice is at most $\cos(\pi/(L^2+G^2))<1$.
Thus the sum of the absolute nontrivial Fourier coefficients of
the probability law is bounded by
$O(K_p\exp(-c s/\log(2K_p)))$ for a fixed $c>0$.
Making $C$ large puts this below one. Fourier inversion gives
positive probability in every residue.

There are $\asymp\log p$ available pairs, so choose $\gamma>0$
sufficiently small. Require the subset sum to vanish modulo 189,
and to equal the remaining discrepancy divided by the first
translation modulo the power of 1597. These specifications are
compatible. No inversion of the first translation modulo three
is allowed or needed. Oddness gives $b'\equiv b\bmod2K_p$.

**FINITE-EXACT at the requested square.** Only 30 adjacent pairs
(60 wrapped blocks) suffice for this part once the other conditions
hold. The coefficient $222336$ already contains $9$. Thus a subset
sum zero modulo 21 suffices to preserve the residue modulo 189.
The replay starts from $\{0\}$ and unions with the translate by
$(G/L)^{2i}$ at each site, working in the indicated residue ring.

| Modulus | First full length | Support one site earlier |
|---:|---:|---:|
| $1597$ | 13 | 1547 |
| $1597^2$ | 26 | 2550407 |
| $21\cdot1597^2$ | 30 | 53555269 |

The smallest lengths refer to the normalized geometric subset sums.
A coefficient with extra divisors of 189 could require fewer sites.
The computation concerns only the swaps, so gives no threshold in
$p$ for all the simultaneous conclusions.

## Physical Fano depth

At each such centre use changes to $J$ equal to
$\pm27m(1,2,-3)$, choosing one common sign so the resulting
height offsets are $1,2,4\bmod7$. Their sum vanishes, they preserve
the height modulo $54m$ and they keep $V$ exactly. One can iterate
through $\lfloor n/(243m)\rfloor$ levels since the largest counter
change is $81m$ per level. This is a tree of presentations, allowing
repeated nodes. The same changes work after the join since
$a\equiv1\bmod7$, and scaling all heights by seven is automatic.
All these bodies have equal size. In the converse body the first
tagged singleton receives from every other body vertex and beats
the mark. The strong seed reaches the initial sink, which reaches
the whole body, so each board is strong. The two seed orders are
six and eight. They have the same parity.

## Twelve flips in the metagraph

In the raw version the two results for the same tail are close in the **ordinary**
flip metagraph, in each lane. Keep all labels outside the 15
positions of $W$ and keep the mark. Only internal arcs in these
positions and their contacts with the mark can differ. There is a
labelling with exactly twelve differing comparisons, hence distance
at most twelve. This is an upper bound, independent of the number
of digits. No shortest-distance assertion is needed.

Use zero-based labels within the seven-vertex core of $C$ with
outmasks $(2,20,9,35,77,23,47)$ and tag mask 17. Number the fifteen
positions from one. At positions 1–7 in $W_0$ place this core
in order $(4,6,3,5,0,1,2)$. In $W_1$ these are seven transitive
positions with tag mask 21. Exactly five comparisons differ including
the tags. Position 8 is untagged in both layouts. At positions 9–15
in $W_1$ place the fully tagged core in order $(4,6,2,3,5,0,1)$.
In $W_0$ these are transitive with tag mask 120. Seven comparisons
differ. All arcs between the three groups have the same orientation
and taking the converse of both bodies preserves the differences.

Consequently the absolute height gap across a distance of at most
twelve can be $\gg Z/T$ even with identical $V$ and the growing
congruence imposed at both ends. Any one-flip walk of this length
between the endpoints must have a jump $\gg Z/T$ somewhere by the
triangle inequality. Intermediate vertices need not retain $V$
or the congruence. The number twelve here is a comparison budget.
The [twelve forest variables](torus-forest-pentagon.md) instead
come from a relative incidence matrix.

In the compensated version keep the same twelve comparisons
and also change fourteen neutral letters. The $E=40$ core in order
$(0,3,1,2,5,4,6)$ differs from the $E=42$ core in its given order
in three comparisons including the attachments. Thus $12+14\cdot3=54$
is an upper bound, with no assertion of minimality.

## What a local replacement would have to do

There is a sharp extra arithmetic restriction on this approach.
In the compensated version keep the singleton prefix and the tail $U$ fixed except for neutral counter changes. Allow
**any** tagged tournament $M$ in place of the raw $W$, still
composed by ordinal sum, even allowing its size to change. Require
the same $V$ and first register congruent to $b$ modulo $2K_p$.
Writing $b_-,b_+$ for the constructed pair sharing that exterior,
every such intermediate first register lies on the rational grid

$$
 b_-+\frac{j}{576}(b_+-b_-),\qquad j\in\mathbb Z .
$$

This is necessary, with no sufficiency assertion. It limits every
replacement of the raw block and any number of complete neutral exchanges retaining the two conditions. No such assertion is made about partial edits inside a neutral letter.

Indeed $V$ is between $49Tf_M f_U$ and $62Tf_M f_U$, so
$f_M\le62F/49$. In particular all local registers are bounded
absolutely. Subtracting the two formulas for $V$ gives

$$
 0=T(f_M-F)(V_U-13g_U)
   +13g_U\big((1+Q_0)(g_M-G)+T(Q_{*,M}-15210)\big).
$$

Since $V_U/g_U\to\infty$ from the long singleton suffix, the
integer $f_M$ equals $F$ for large $p$. Now $1+Q_0$ is odd,
so $T\mid g_M-G$. Boundedness gives $g_M=G$, then
$Q_{*,M}=15210$. This uses equality of the free register as an
integer, before any modular argument.

The tail starts with a fully tagged singleton, so $T_{*,U}=0$.
The initial prefix has $S_{\rm pre}=0$. Thus, measuring changes
relative to $W_0$, the exact first-register difference is
$\Delta P V_U-13g_U(\Delta(E_*+S_*)+2\Delta J)$.
Here $\Delta J$ is measured from the lower counter and the neutral
step applies since $g_M=G$. The leading congruence (1a)
and the intermediate congruence both hold modulo
$1597^{\lfloor\gamma\sqrt{\log p}\rfloor}$. Eliminating $V_U$
and cancelling the units $13g_U$ and $576$ gives

$$
 181\Delta P-193(\Delta(E_*+S_*)+2\Delta J)\equiv0
 \pmod {1597^{\lfloor\gamma\sqrt{\log p}\rfloor}} .
$$

The left side is bounded, so this time the quotient **does**
vanish. The primitive direction is $(193,181)$ since
$(111168,104256)=576(193,181)$. This proves the grid statement.

In the raw version use (1) instead, with the reduced modulus.
Now $(111168,104284)=4(27792,26071)$ and the identical elimination
gives the grid $b_-+j(b_+-b_-)/4$. This applies in particular along
the twelve-flip walk when $V$ and the reduced congruence survive.
The two grids are relative to their respective endpoints.

In particular one can keep all the multiplicity conclusions while
excluding **every** such middle replacement for a subfamily.
Restrict the open interval for $y$ further to

$$
 80<F(Ty-I)-53711-193\cdot300<100 .
$$

This is a fixed positive fraction of the former interval and still
lies inside it. Any exact replacement would require
$F(Ty-I)=53711+193j+G P_U/f_U+o(1)$ by the slope formula.
It applies uniformly since $f_M\ge2^{|M|}$ bounds replacement
size, so only a fixed finite alphabet was added. The final variable
term lies in $[0,65]$ before the vanishing error. Thus the
displayed interval is impossible. In the raw case the $P$ step
is $27792=144\cdot193$, so the same exclusion holds. This obstruction concerns the
fixed exterior and the indicated subfamily only. It leaves open
both changes of exterior and the unrestricted metagraph rank test.

## What this leaves

For a listed partner the proof supplies physical points on the exact
horizontal arithmetic progression $(b+2K_p e,V)$ with both signs of
$e$. In fact **the particular two branches used in the proof miss
zero by construction**. Their first switch separates the slopes
from $y$. A transfer through the intervening gap must use other
boards. A sufficient local condition would be a chain of physical
ports with $V$ fixed and first register in $b+2K_p\mathbb Z$ crossing
from one branch to the other with steps of magnitude at most $2K_p$.
The discrete intermediate value argument would then force $e=0$.
Neither adjacency of the underlying tournaments nor a rational
average provides this condition. One ordinary hit suffices, since
the left port already has its sevenfold copy.

The [replay](../04-computation/experiments/torus_port_bridge.py)
checks selector arithmetic, loss of equality under a one-bit error,
and congruence edge cases. It uses published register inputs only.
No tournament or tiling fibre is enumerated.
