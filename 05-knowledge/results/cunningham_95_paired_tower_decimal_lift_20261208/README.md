# 23, 47, 95: a physical paired tower and a decimal phase lift

This extends the [shared 23/47 clocks](../decimal_2047_dual_repunit_20261208/README.md)
and the [23-adic Pythagorean strip](../23_89_3851_pythagorean_phase_20261208/README.md).
The new geometric result is one marked strong tournament family
with a repeatable +1-doubling on its lower rail, −1-doubling on its
upper rail, and a single physical arc flip joining them at each height.

## 1. The prime chain breaks at 95, but two different structures survive

The [Cunningham first-kind recurrence](https://www.sciencedirect.com/science/article/pii/S0022314X11001521)
is \(F(x)=2x+1\). The integer rail through 11 is
\[
F^j(11)=12\cdot2^j-1:
11,23,47,95,191,383,767,\ldots .
\]
95 is composite, \(5\cdot19\), and 767 is \(13\cdot59\).
Both bases 2 and 3 still have the same order at 95, but it is 36,
not the preceding rung 47:
\[
\begin{array}{c|rrrrr}
q&23&47&95&191&383\\\hline
\operatorname{ord}_q(2)&11&23&36&95&191\\
\operatorname{ord}_q(3)&11&23&36&95&191
\end{array}
\]
At 95 the two CRT coordinates have orders 4 and 18. In fact
\(3=2^{31}\pmod{95}\), so both generators still generate the
same size-36 subgroup, and the relative unit \(3/2\) has order
six. But \(2^{47}\equiv53\) and \(3^{47}\equiv67\bmod95\);
the prime-rung return rule fails. Both bases are nonsquares at
each of 5 and 19, so their **Jacobi signs are +1 at 95** without
either being a square there. The composite clock loses exactly
that local distinction if only the product sign is recorded.

This break has a periodic return in the original integer rail:
\[
5\mid F^j(11)\iff j\equiv3\bmod4,\qquad
19\mid F^j(11)\iff j\equiv3\bmod18.
\]
Indeed \(12\cdot2^3\equiv1\) at both primes. Thus the full
95 packet recurs exactly at \(j\equiv3\bmod36\). The common
order 36 is not an approximate clock: it is precisely the
index period of the recurring obstruction. The sum \(5+19=24\)
recovers the earlier decimal-carry label arithmetically; it
does not derive the clock (the lcm does).

## 2. A physical tournament tower which does not stop

Let \(a\to b\to c\) be transitive, and add an increasing transitive
clone block \(X=(x_1,\ldots,x_t)\). Set \(X\to a,b\) and \(c\to X\).
The single-clone tournament is the old strong \(H=5\) board.
Every full path visits X once or twice: a gap between X runs
must contain c, because X can't go out and return without it.
With one visit there are five exterior templates. With two visits
there are three templates: the gap between X runs is \(a,c\),
\(b,c\), or \(a,b,c\); all unused old vertices, if any, are
forced after the second visit. Hence
\[
H_t^-=5+3(2^t-2)=3\cdot2^t-1.
\]
The proper nonempty subsets of X specify the first run, both runs
being internally increasing. The boundary addresses can be marked
as follows: of the six pairs (template, empty/full), use five to
label the one-run paths and leave one address out. Choose the
omitted address to be the all-zero word in a fixed template,
so appending a bit doubles all old addresses and adds one extra
nonzero extension of the omitted address. This gives an explicit
path-word bijection realizing \(H\mapsto2H+1\) along the lower rail.
It does not claim that boundary re-encoding is induced deletion
of the newest clone for each individual path.

For \(t\ge2\), mark the final clone \(y=x_t\) and reverse **only**
\(y\to b\) to \(b\to y\). This gives
\[
H_t^+=3\cdot2^t+1.
\]
Here is a literal bijective proof of the net two. Compare paths
using the marked spoke and contract the used adjacent pair to z;
only paths using that pair are removed or added. Let x in the
following words denote one run of the other \(t-1\) clones.

| Used direction | One-run templates | Two-run templates |
|---|---|---|
| \(yb\) | \(acxz,\ xacz,\ zcxa\) | \(xacxz,\ xzcxa\) |
| \(by\) | \(acxz,\ zacx,\ cxaz,\ cxza,\ xzac\) | \(xacxz,\ xzacx\) |

For the old direction, the contraction gives \(z\leftrightarrow c\)
and no edge \(z,a\); for the new, it gives \(z\leftrightarrow a\)
and no edge \(z,c\). On both there are \(x\to z,x\to a,c\to x,a\to c\)
with x the clone interface. The same unique c gives at most two
runs. The single-run words in the table follow these arcs, and
a two-run word must have c between the runs preceded by either
a or z in the old version, or a in the new. This enumerates the
listed templates. Match the common two-run template to itself
and the other to the other using the identical clone subset.
The old one-run set embeds into the new by keeping \(acxz\) and
sending the other two to \(cxaz,cxza\), leaving two named extras.
Hence the marked lost and gained counts are respectively
\[
2^t-1,\quad 2^t+1 .
\]
The two tournaments have exactly \(2^{t+1}\) words in common.
At t=1 the other clone block is empty, and reversal gives 5
again, not the forbidden count 7. The table is explicitly t≥2.

Growing X **before** y retains the terminal mark; both old boards
embed in their respective next boards with the same old arcs.
The lower rail realizes \(H\mapsto2H+1\); the upper rail realizes
\(H\mapsto2H-1\). Both are strong (from c one reaches all clones;
a reaches c, and b reaches c even after the flip; at least one
unflipped clone reaches b). Thus
\[
(11,13),\ (23,25),\ (47,49),\ (95,97),\ (191,193),\ldots
\]
are genuine shared-arc pairs. At 95 the single flip
**keeps 64 paths, loses 31, and gains 33**. At 191 the changed
families have sizes **63 and 65**, the pair from the
[centered-spoke construction](../cullen_woodall_carmichael_spokes_20261208/README.md).
The word-sizes agree; this doesn't assert the changed families are
themselves path languages of those other witnesses.

For context, these rails also delimit where the **other** arithmetic
children fall: the lower rail's minus-child is
\(3(2^{t+1}-1)\), and the upper rail's plus-child is \(3(2^{t+1}+1)\).
An ordered join with a triangle realizes them when the corresponding
repunit factor is realized. The lower rail at t=2 would need
\(3\cdot7=21\); the upper start at t=1 would need 7.
These are exact boundary failures of this restricted architecture,
not a universal proof that no other gap exists, nor an induced
both-sign continuation along all target addresses.

## 3. −11 is a two-digit reflection; 87 is the one preserving the rail

Since \(11=1+10\), its ordinary powers carry one memorable digit:
\[
(-11)^n\equiv(-1)^n(1+10n)\pmod{100}.
\]
Thus 89 has exactly this decimal reading at two digits.
But the reflection commuting with \(F(x)=2x+1\) is
\(x\mapsto-x-2\), not \(x\mapsto-x\), since \(x+1\) is the
coordinate that simply doubles. The cofactor just before the
old decimal shift happens to be \(87=3\cdot29\):
\[
2^{11}-1=23(87+2),\qquad 87\equiv-11-2\bmod100.
\]
The 87 and 89 rails are exactly \(2^{j+1}\) apart after j steps,
while \(F^j(87)\equiv-F^j(11)-2\bmod100\).
The \(89,179,359,719,1439,2879\) chain is a different prime
segment from \(11,23,47\) (see
[the Cunningham examples in this survey](https://www1.claremontmckenna.edu/pages/faculty/lenny/papers/bateman-horn.pdf)).
A two-digit starting negation alone is not an equivariance law.

There is also an exact higher-digit separation. The unit ratio
\(89/(-11)=1-100/11\) is congruent to 1 at both 2 and 5 to
precision exactly two. For positive n the difference of powers
therefore has
\[
v_2(89^n-(-11)^n)=2+v_2(n),\qquad
v_5(89^n-(-11)^n)=2+v_5(n).
\]
This follows by the standard binomial lifting for a unit congruent
to 1 mod 4 or mod 5. The last decimal digits agree to **exactly**
\(2+v_{10}(n)\) places, where \(v_{10}(n)=\min(v_2(n),v_5(n))\).
An individual period is different from the relative agreement:
for \(k\ge2\),
\[
\operatorname{ord}_{10^k}(-11)=2^{\max(1,k-2)}5^{k-1},\qquad
\operatorname{ord}_{10^k}(89)=2^{\max(1,k-3)}5^{k-1}.
\]
For proof, both bases require an even exponent for a return modulo
5, and for even n their 5-adic return valuations are \(1+v_5(n)\).
Their 2-adic valuations are respectively \(2+v_2(n)\) and
\(3+v_2(n)\), by factoring the odd-unit sum and difference in the
even-exponent lifting formula. The first disagreement in individual
periods occurs at **four decimal places: 500 versus 250**.
This is the decimal version of keeping the visible address, the
relative carry, and the full return period distinct.

Replay: node replay.cjs verifies the path counts, marked path partitions,
clock table, and decimal period controls.
