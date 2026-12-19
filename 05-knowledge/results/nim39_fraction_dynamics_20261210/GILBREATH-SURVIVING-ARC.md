# A surviving arc rules out the third Sierpiński mask

**PROVED using the prime-sign inputs of [the two-mask theorem](GILBREATH-TWO-MASKS.md).** The [near-opposite coincidences](GILBREATH-THREE-MASKS.md) necessary for a third mask also rule it out. The reason is geometric. Two translated bit tests at the same scale can overlap only on one arc. Every larger test of either mask keeps or drops that entire arc in each period. Its signed mass therefore becomes a single number, even if most of the low words on it cancel.

**Consequences for Gilbreath.** The unconditional [paid Nim weight bound](GILBREATH-EIGHT-NIM.md) holds after deleting **any three dates**. For a first failure of depth $n$ and half-gap height $h>1$, assume every consecutive stretch of odd winner heights through the last earlier wall one has length at most $n^\alpha$ for fixed $0<\alpha<1$. For all sufficiently large such failures the same winner must pay as follows.

| Final height | Odd payments after $n^\alpha$ | Total positive payments |
|---|---:|---:|
| even | at least 8 | at least 10 |
| odd | at least 7 | at least 9 |

Thus the source is at least **12** in half-gap units. The counts are necessary conditions, with no effective threshold asserted. A long odd plateau is still allowed.

## Three translated masks with an arbitrary low table

Continue in the unattained case of [the local two-mask exclusion](GILBREATH-TWO-MASKS.md#a-local-two-mask-exclusion), with exponent $\beta>1/2$ as there. Fix $0<a<b$. We prove that the actual signs $\chi_4(q_i)$ of the consecutive odd primes cannot be written on $n^a\le i\le n^b$ as
$$
                 F_{i\bmod d}(A(i),B(i),C(i))                   \tag{1}
$$
for all sufficiently large $n$. Here $d\le n^a$ is dyadic, each input is a Lucas mask $P_M(i-c)$ with its own arbitrary nonnegative order and integer shift, and the sign table is arbitrary. All choices may depend on $n$. The attained case for the winner consequences follows directly from [the fixed-number deletion result](GILBREATH-EIGHT-NIM.md).

Suppose (1) holds on a sequence. We detail the selection of scales. The following facts about fixed internal power bands were proved in [the triple argument](GILBREATH-THREE-MASKS.md#why-almost-opposite-phases-are-necessary).

1. Every list needs a bit in each such band eventually. Otherwise it can be absorbed on a smaller band, contradicting the two-mask exclusion.
2. A given pair cannot both vanish on intervals of length $\gg H$ inside $[H,4H]$ at three scales separated by fixed exponent gaps. Those intervals expose the remaining list alone, whose two different later weights force a forbidden affine profile.
3. For any chosen mask $A$, in any fixed internal band one can select a bit $H$ of $A$ and an interval $I_H\subset[H,4H]$ of length $\gg H$ on which $A=0$ and the other lists' bits at or above $H/8$ all pass. The remaining lists' bits below $H/8$ have a common dyadic period $P_H=o(H)$, including $d$. Indeed, among nine separated candidate bits, at most eight scales need be dropped by the two limit tests there. As usual pass to a subsequence. The selection works in finitely many disjoint fixed bands simultaneously.

For each of the three pairs in turn, restrict to a smaller fixed internal band and subsequence without coincident bit positions if one exists. Otherwise that pair has a coincident bit in every fixed internal band eventually. This latter property persists under further restrictions. At the end raise $d$ to a dyadic cutoff just above the lower endpoint, absorbing lower tests in the table. Freeze all tests above the upper endpoint on a still smaller fixed band. They must pass, since one failed test would leave only two masks. This operation preserves the dichotomy on the interior.

Expand the table as a multilinear real polynomial in its Boolean arguments. By passing to a subsequence and relabelling, arrange that the mean singleton coefficients for $B,C$ have the same weak sign. If their bit lists are disjoint, [the disjoint-list proof](GILBREATH-THREE-MASKS.md#varying-the-low-residue-costs-at-most-one-over-the-entire-gasket) applies directly. After suppressing $A$, that proof uses disjointness only for $B,C$. Thus suppose $B,C$ have coincident bits in every fixed internal band.

### Isolating a shared level

In each of finitely many prescribed internal bands we can choose a shared bit $J$ of $B,C$ such that

* the intersection of the two required halves modulo $2J$ has length $o(J)$, possibly zero,
* the largest bit of either list strictly below $J$ is $o(J)$.

Indeed take three separated internal subbands in the given band and a shared bit in each. Pass to limits of the ratios in both conditions. A positive first ratio gives a common zero interval of comparable length because the two complementary halves intersect in the same length. A positive second ratio gives one too. Use the smaller bit from one list and the shared bit from the other. The smaller period divides $J$. Inside a zero half of length $J$ for the larger bit there is a consecutive zero interval at least half as long as the smaller bit. Either type of failure thus supplies a common zero interval on $[J,4J]$. Three failures contradict fact 2.

Choose seventeen scales $H_0,\ldots,H_{16}$ in increasing separated bands as in fact 3. Choose two shared bits $J_0<J_*$ as above below the first scale and another $J_j$ between every two successive scales, all with positive exponent margins. Pass to a common subsequence for these finite choices.

## The measure left after one coincidence

On $I_H$ suppress the first variable. With $r=i\bmod d$ and lower tests $B_H,C_H$ restricted to $[d,H/8)$, the signs equal
$$
      U(r)+V(r)B_H(i)+W(r)C_H(i)+Y(r)B_H(i)C_H(i).
$$
Use $u,v,w$ for the means of $U,V,W$ and $p_H,q_H$ for the fractions of inputs passing each individual list. Each fraction is $2^{-s}$ with $s$ its bit count, even at each fixed residue. The two singleton means $v,w$ have the same weak sign.

First we bound the unfinished pieces in $U,V,W$. On $I_{H_0}$ the patterns $00,10,01$ of the two lower tests each occur at every residue modulo $d$. For $00$ this follows from $p_{H_0}+q_{H_0}<1$, by using several intervening bands to guarantee enough bits. For $10$ use $J_0$. The half passing the $B$ bit there contains a contiguous interval of length $\gg J_0$ failing the $C$ bit. The lower $B$ tests have period $o(J_0)$ and at least one solution at each fixed residue, so they can all pass on that interval at the chosen residue. The higher $B$ tests below $H_0/8$ can be satisfied by choosing the remaining digits successively, preserving this congruence modulo $2J_0$. The reverse argument gives $01$. An entire period fits away from the ends of $I_{H_0}$.

As in the triple argument, the cuts at the two translation residues split each $d$-block into at most three fixed subintervals on which both indicators are constant. Thus each of the three patterns is available on each such subinterval in some complete block. By subtracting observed words there, every incomplete period sum of $U,V,W$ is $O(E)$ for $E=H_0^{\beta+o(1)}$. Here we use the actual prime oscillation upper bound on the first scale. Consequently sums over any interval of length $L$ of $U$, $VB_H$ and $WC_H$ together equal
$$
   L(u+v p_H+w q_H)+O\big(E+P_H(|v|p_H+|w|q_H)\big).              \tag{2}
$$
For each singleton separately align the $d$-blocks at its own shift. Every complete activated block has the same sum, and the discrepancy in activated block count is at most the count in one period.

### The interaction is a repeated signed arc

Set $R=2J_0$. At the shared bit $J_0$, the two passing halves intersect in one cyclic arc $K$ modulo $R$, or are disjoint. In the nonempty case its interior contains neither translation origin modulo $R$, since these are the ending boundaries of the two halves. We use half-open arcs on the integer lattice. All higher bit tests in either list change only at one of these two residues modulo $R$. Consequently **on each lift of $K$ every higher test is constant**.

Each potentially surviving copy therefore carries the same word on $K$, namely $Y(i\bmod d)$ multiplied by the tests of both lists strictly below $J_0$. For a chosen scale $H$ denote by $t_H$ the fraction of these copies retained by all tests strictly above $J_0$ and below $H/8$. If the arc is empty set $t_H=0$. Otherwise count copies at any one fixed point of $K$ and its translates by $R$. This gives a periodic count of period $P_H/R$ in the copy index. Let $y$ be the sum of the common word on $K$ divided by $R$.

If no copy survives at $H_0$, none survives later and the interaction can be omitted. Otherwise a retained whole copy occurs inside $I_{H_0}$. Each subword of this copy has sum $O(E)$. For this stronger bound we need all four higher patterns on **whole copies**, since $R$ may exceed $E$. A retained copy supplies pattern $11$. For $10$ use the second isolated bit $J_*$ below $H_0$. Hold a single point on $K$ fixed modulo $R$, and use exactly the earlier $10$ argument for the tests strictly above $J_0$, now with low modulus $R$ in place of $d$. This gives $10$ at that point in some lifted copy, hence throughout the copy. It fits in the first interval since $P_{H_0}=o(H_0)$. The same argument gives $01$, and the union bound again gives $00$. The alternating sum of the four actual sign words on these congruent arcs is precisely the interaction word. This proves the $O(E)$ bound on every subword.

Thus over any interval of length $L$, the interaction contributes
$$
                 L y t_H+O(E+P_H |y|t_H).                         \tag{3}
$$
Indeed align periods of length $R$ at the beginning of $K$. Every retained full period contributes $Ry$, the two partial periods cost $O(E)$, and a leftover interval of complete copies has discrepancy at most the full retained count $t_H P_H/R$.

### Relative contraction at a later shared bit

Adding a higher test at a new bit $J>J_0$ can only decrease the retained fraction. If just one list tests that bit, the fraction is multiplied by $1/2$ exactly. At a fixed point of $K$, the lower decisions repeat with period dividing $J$, and across two consecutive such $J$-intervals the bit passes exactly once in each corresponding pair. If both lists test the bit, the multiplier is at most $1/2$. In particular $t_H/p_H$ and $t_H/q_H$ cannot increase as the threshold rises.

At an isolated shared bit $J_j$ between successive chosen scales, both ratios actually contract by a factor $o(1)$, provided the old retained fraction is nonzero. The preceding decisions have a period $P'=o(J_j)$ divisible by $R$ and dividing $J_j$. In one period $2J_j$ the new passing arc has length $L'=o(J_j)$. At most $L'/P'+2$ periods of old retained points can meet it. Thus the surviving fraction is multiplied by at most
$$
                       (L'+2P')/(2J_j)=o(1).
$$
Each marginal fraction meanwhile loses just a factor two at this bit.

## One slope must survive

Combine (2) and (3). The three unsigned groups are
$$
                |u|,\qquad |v|p_H+|w|q_H,\qquad |y|t_H.
$$
As in the [seventeen-scale argument](GILBREATH-THREE-MASKS.md#a-forced-slope-on-one-of-the-seventeen-scales), they are the absolute values of their signed contributions. Each later group divided by an earlier one drops by at least a factor two at each step while both are nonzero, by the relative contraction just proved. A vanished interaction stays zero. The sum of the groups cannot vanish at a later scale, since that would bound all interval sums there by $O(E)$, contrary to prime oscillation.

At some scale among $H_1,\ldots,H_{16}$ the absolute total slope is therefore at least one third of the sum of the groups. The period is $o(H)$, and $E$ is power smaller than $H^\beta$. By the same [affine-limit contradiction](GILBREATH-TWO-MASKS.md#the-two-weights-cannot-both-cancel), (1) is impossible.

To deduce the Nim assertion, keep three arbitrary masks in the last step of the two-mask proof. The same bounded number of residual run boundaries can be avoided on a fixed power band. This yields (1), a contradiction. For the counts, use [the entrance and exit pairing](GILBREATH-THREE-MASKS.md#pairing-actual-entrance-and-exit-dates) with **four** assigned dates above $n^{\alpha'}$ for $\max(2/3,\alpha)<\alpha'<1$. Every actual odd interval contributes two late payments. At most one extra mask lacks its paired entrance and only for odd $h$. The first step and the primitive cut by row $\lfloor n^{2/3}\rfloor$ contribute two more.

**Boundary.** The preserved arc argument concerns a product of two translated tests. A third translation could cut the interior of that arc. Also the three slope groups rely on the two exposed singleton signs agreeing. An additional unrestricted mask would require a new argument even in the disjoint case.

**FINITE-EXACT illustration.** Run `python3 -B gilbreath_surviving_arc.py` here. The [checker](gilbreath_surviving_arc.py) tests every dyadic width 2 through 128, each designated shared bit, relative translation and pair of higher lists. Of 798,830 cases, 342,391 have empty initial arcs and 253,097 retain at least one copy. It checks whole-arc retention, exact single-bit halving and the shared-bit contraction inequality.
