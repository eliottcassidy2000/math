# Synchronizing the 5-adic and 13-adic addresses of a common error

**PROVED with FINITE-EXACT inputs.** Use the compensated version of
the [moving-root bridge](torus-port-bridge.md), including its notation
$K_p=189\cdot1597^{\lfloor\gamma\sqrt{\log p}\rfloor}$,
$G=65$, $F=249856$, $L=999424$. A joined pair has heights

$$
 p+2aK_p e,\qquad 7p+14aK_p e,\qquad e=(b'-b)/(2K_p).
$$

For every sufficiently large prime $p$ and every prescribed bridge
address on the left, take **any** $d$ with
$1\le d\le\lfloor r/3\rfloor$, where
$r=\lfloor(\delta/8)\log_L p\rfloor$. Prescribe any binary word
of length $d$ on the right, starting with the raw 12-flip switch
and continuing with wrapped switches. For each of the more than
$p^{.629}$ physical left ports, there are $\gg p^\delta$ distinct
integral partners and at each such partner physically paired right
boards with

$$
                \boxed{e\equiv0\pmod {65^d}}
$$

and the prescribed initial word. These have the same free register
$V$ as the arithmetic partner. The constants use sufficiently small
$\gamma$ in the bridge. At the largest $d$ the extra modulus is
$\asymp p^{(\delta/24)\log_L65}$, a positive power of $p$.
The right word is on the lower or upper side according to its
first bit. **OPEN.** Its signed error is still nonzero. This result
synchronizes two compulsory residue strings at the same partner.

The residue restriction is real even though the gcd of the attainable
error differences is one. For the two-branch switch family defined
below there are exactly $2^d$ error residues modulo $65^d$ at any
one selected partner. The $2^d$ projections to **each** of $5^d$
and $13^d$ are already distinct. Choosing unrelated lifts at the
two primes need not correspond to a physical word. This is an
instance of the [local support versus bounded height distinction](../00-navigation/META-PATTERNS.md#separate-local-support-from-bounded-height-coverage).

## 1. The shared binary address

Work with the same initial singleton prefix, raw $W_i$, $r$ wrapped
$B_i$, $n$ neutral letters of either type, calibration guards and
final tagged singletons as in the bridge. The first register is
$b'=29g+62P-13E$ and the second is $V=49f+13(g+Q_*)$. Allow all
switch bits and neutral alternatives, retaining the fixed $V$ and
imposing $b'\equiv b\bmod 2K_p$. Use $V$ coprime to $5,13,23$,
as assured below.

Let $A$ contain the initial singleton prefix and the first $d$ chosen
switches, with $U$ everything following it. Then $g_A=65^d$,
$f_A=T F L^{d-1}$ is a unit at 5 and 13, and $65^d\mid g_U$.
By [ordinal composition](../05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/ORDINAL_SELECTOR.md),

$$
 V=f_A V_U+13(g_A+Q_{*,A}-f_A)g_U,\qquad
 b'=g_A b'_U+P_A V_U-13(E_Ag_U+S_{*,A}(g_U-T_{*,U})).
$$

Here $b'_U$ and $V_U$ use the same two linear register formulas on
$U$ alone. Since the switch at the start of $U$ has a tagged first
singleton, $T_{*,U}=0$. Therefore

$$
                    b'/V\equiv P_A/f_A\pmod{65^d}.               \tag{1}
$$

If two words first differ at index $i<d$, numbering from zero,
the difference of their $P_A$ is, up to sign,
$65^i\Delta P_i L^{d-1-i}$ modulo $65^{i+1}$. The two options
for $\Delta P_i$ are $111168$ at the raw site and $222336$ later.
They are units at both primes. Hence the differences of the two
errors have valuation exactly $i$ at **both** 5 and 13. A prescribed
initial string can always be completed to $b'\equiv b\bmod 2K_p$
on either side, by leaving the later neutral counters and correction
pairs free. The leading correction of 14 neutral choices is absorbed
by their margin. This proves the exact residue support claim.

## 2. Working backwards to align the target

The bridge fixes the left word using the $42DQ^i$ swaps modulo
$1597^2$ before choosing size. Keep this left side and a single one
of its calibrated ports $(a,c)$. Thus

$$
 (b,V)=(b_0-2ct,V_0+at),\quad ab+2cV=p,\quad
 \gcd(a,2c)=1,\quad \gcd(a,13\cdot17\cdot61)=1.
$$

The bridge first prescribes one class of $t$ modulo
$K=189\cdot1597^2$, and takes all its lifts modulo $K_p$.
For each lift it needs a prescribed complementary-end reading $Q_0$
of the initial singleton prefix modulo $K_p/9$, to keep the two
branches congruent. Its allowed $P$ reading $I$ has the first ten
bits fixed at 522 and the final bit at zero. We can also specify
$I\bmod65$.

Indeed $Q_0$ is the bit reversal of the complemented prefix.
Put $D=K_p/9$. Among the $T/2^{11}$ prefixes with those fixed bits
each $Q_0\bmod D$ occurs $T/(2^{11}D)+O(1)$ times.
At any character $k/65$ of $I$ with $1\le k<65$ and any character
$h/D$ of $Q_0$, the free bits are independent with respective phases

$$
 t_i=k2^i/65-h2^{\log_2 T-1-i}/D,\qquad
 2t_{i+1}-t_i=3k\,2^i/65 .
$$

The right hand side has distance at least $1/65$ from the nearest
integer. In each consecutive pair a phase has distance at least
$1/195$, giving a factor at most $\cos(\pi/195)<1$. Thus the
normalized character average is $O(T^{-c_*})$ for an absolute
$c_*>0$. Fourier inversion and $D=p^{o(1)}$ give $\gg T/K_p$
prefixes for each joint prescription.

For a specified switch word the expression
$P_A/f_A=(I+\beta)/T$ has $\beta$ independent of $I$ and denominator
dividing $F L^{d-1}$. At 13 choose $I$ to make

$$
                a P_A/f_A+2c\equiv p/(62Z)\pmod{13}.
$$

This uses $13\nmid a$ and enforces compatibility with $V\equiv62Z$
there. At five choose $I$ to make the same left expression nonzero.
If $5\mid a$ this is automatic since $5\nmid c$. Otherwise one
class is forbidden. The two prescriptions cost only a fixed factor.

Now require
$$
                    f_A b-P_A V\equiv0\pmod{65^d}.
$$
Its step in $t$ is $-2c f_A-a P_A$, a unit at both primes by
construction. Impose the resulting unique class simultaneously
with the old lift modulo $K_p$. Then $V$ is a unit at both primes
since $p$ is a unit, and $V\equiv62Z\bmod13$ as required.

The suffix mesh $13f_0$ has gcd exactly 13 with $aK_p65^d$, where
$f_0=T F L^r976^n272^u$. Indeed the prime factors of $f_0$ lie
in $2,17,61$. The one shared congruence modulo 13 has just been
enforced. The available $V$ interval has length $\asymp Z/T$
and thus $\gg Z/(T f_0 a K_p65^d)$ choices remain per prefix and
lift. Discard $23\mid V$. If $23\mid a$ it never occurs, otherwise
it costs at most a $1/23$ fraction and one endpoint since the
progression step is a unit there. The progressions grow since
$65^d\le p^{\delta/24}$. Summing over the $\gg T/K_p$ prefixes and
$K_p/K$ lifts leaves $\gg p^\delta$ different partners, by the
same disjointness proof as in the bridge. Different prescribed
switch words also yield disjoint partners at a fixed left port.
Indeed $y=b/V$ determines $I=\lfloor Ty\rfloor$, and then (1)
is injective on the initial bits.

Complete the word using later switches as in §1. Equation (1)
now gives the announced precision for $e$. If desired, keep
$\lfloor r/6\rfloor$ more independent switches free before the
correction pairs. Their first differences give a positive power
of $p$ distinct physical readings per chosen partner. Varying
the neutral counter there retains the $65^d$ reading, including
on the physical Fano trees.

## 3. Exact gcd after imposing the target residue

In this same family, let $\mathcal E_w$ denote **all** realized signed
errors satisfying $b'\equiv b\bmod 2K_p$ with a fixed $i$-bit prefix
$w$, $0\le i\le d$. Then

$$
                  \gcd(\mathcal E_w-\mathcal E_w)=65^i.         \tag{2}
$$

In particular the empty prefix gives gcd one even though there are
only two allowed classes modulo 65. The gcd measures the subgroup
generated by differences. The image of actual choices need not
be closed under adding these differences.

**A residue slice lemma.** Suppose an additive family of integer
shifts contains zero in every coordinate. Assume three disjoint
groups of coordinates can each achieve every residue modulo $m$
and the gcd of all shifts is one. Keep the states with a fixed sum
modulo $m$. Their pairwise differences have gcd $m$.

To prove the lemma, let $D$ be any positive integer such that the
selected sums are all equal modulo $mD$. Each of the three groups
has a well-defined lift $\phi_j:\mathbb Z/m\to\mathbb Z/(mD)$ of
its shifts, with $\phi_j(0)=0$. Indeed a common choice from another
group completes two equal residues to the prescribed sum. Given
arbitrary $x,y,h$, use the third group to complete $x,y$ to the
required residue. Compare $x+h,y-h$ with the same completion.
Thus $\phi_1(x+h)-\phi_1(x)=\phi_2(y)-\phi_2(y-h)$, independent
of $x,y$. All three lifts are the same homomorphism, by permuting
the roles. The image is killed by $m$ and hence divisible by $D$.
Any remaining coordinate shift can be compared with zero by
rebalancing the first group, so it too is divisible by $D$.
Therefore $D=1$. This proves the claim, also ruling out a constant
slice.

**Application.** With $i$ initial choices fixed, all remaining
first-register shifts are independent and additive. This follows
from the switch formula, since $f,g,Q_*$ are fixed and the boundary
terms for wrapped switches agree. A change at the raw position
uses the unadjusted $\Delta E=104284$ with the neutral choices
as separate coordinates. Divide every shift by $2G^i$. For $i>0$
let $U$ follow the first free wrapped switch. The normalized
change there and the change of a single neutral letter are
$$
            111168 V_U-13\cdot107752g_U,\qquad -13g_U .
$$
For $i=0$ let $U$ follow the raw switch and replace the two
coefficients $111168,107752$ by $55584,52142$. All other normalized
shifts are integers by the same formulas. The two displayed shifts
are coprime. Indeed $g_U$ has prime support in $5,13,23$ and
$V_U$ is a unit at those primes whenever they divide $13g_U$.
For 13 this follows from $49f_U$. At 5 or 23 dividing $g_U$,
$V\equiv f_{\rm pre} V_U$ there and $V$ was chosen a unit.
Both first coefficients are units at all three primes.

Reserve three disjoint groups of later adjacent pairs and neutral
choices, each containing a positive proportion of the post-prefix
sites. In each group, 189 consecutive neutral counter settings cover
the classes modulo 189 by the unit step. Then choose the adjacent
pair changes by the [geometric coverage argument](torus-port-bridge.md#geometric-translations-at-fixed-v)
to keep the result modulo 189 while reading any desired residue
modulo $P_*=K_p/189$. The geometric ratio and the unit condition
at 1597 are unchanged by normalization since $2G^i$ is a unit.
The proof only needs sufficiently small $\gamma$ for three separate
groups of length $\asymp\log p$. Thus the lemma at $m=K_p$ applies
after normalizing, and restoring the factor in $e$ proves (2).

No integer intermediate value principle follows. For example,
selecting the desired common prefix in §2 makes all its errors
multiples of $65^d$ of pairwise gcd precisely $65^d$, yet they
remain strictly on the side chosen by the raw switch. The
[exterior replacement estimate](torus-exterior-grid.md) remains
a constraint. Even losing a factor $65^d\le p^{\delta/24}$ in
that fraction bound leaves a power saving against the indicated
larger replacement set.

The [arithmetic checks](../04-computation/experiments/torus_saturated_errors.py)
verify the residue pairing, singular coefficient cases, the
prefix rule and small positive and negative controls for the
slice lemma. Run `python3 -B 04-computation/experiments/torus_saturated_errors.py`
and compare the [output](../04-computation/experiments/torus_saturated_errors.txt).
No theorem here uses path-total computation at a metagraph node.
