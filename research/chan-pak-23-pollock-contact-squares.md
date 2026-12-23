# Two independent contact changes through 23 and a cube-root window for the common count

**PROVED, with finite profiles.** Write \(H\) for the number of directed
Hamiltonian paths. For every sufficiently large real \(X\), strong tournaments
differing at one apex contact realize \(L,L+2\) with
\[
                        |L-X|\ll X^{1/3}.                    \tag{1}
\]
Both can be put on either requested side. More generally we may prescribe
\(L\equiv z\bmod M\) for any odd \(z\) and fixed positive \(M\), at cost
\(O(M^C X^{1/3})\) for an absolute constant \(C\). This is uniform for
\(M\le X^\delta\) for some absolute \(\delta>0\). The order is \(O(\log X)\). Section 7 also gives a cube-root window
with an exact sevenfold companion and an additional condition for residues.

**PROVED.** On a separate sequence of scales, one of the same two endings
realizes a commuting square of **single** contact changes at every
[Pollock rung](chan-pak-pollock-and-the-ternary-ladder.md). Its four heights
are \(L,L+2,L+F(a),L+F(a)+2\). Thus the unit repair still works on the
very board on which the correction was made. The square uses two different
apices. The first two rungs cannot compose within this particular square
construction. See the [exact chains](chan-pak-23-common-height-chains.md)
for what can be done by changing presentations.

## 1. One extra choice of the two marked vertices

Use a transitive spine, apices \(a\to b\), and letter \(2u+v\) for
the win bits of \(a,b\). At width four the pairs
\[
                    1021\to1121,\qquad 1030\to1130
\]
are isomorphic **as pairs across one changed edge**. In the vertex order
\(a,b,1,2,3,4\), the respective images in the second presentation are
\(4,b,1,2,a,3\). Checking the fifteen comparisons in both orientations
suffices. In particular this changes which vertex is free to act as the
other apex. With a leading 2 the old pair gives \(69,75\), the new one
\(71,73\). An isomorphism of the seed does not preserve a prescribed
interface for adding vertices.

Prepend the binary expansion of \(n\), doubling every digit to give letters
0 and 2. At zero use the empty prefix. Define
\[
 P(0)=0,\quad P(2q+j)=P(q)+j(q+[q\text{ odd}]),\quad j=0,1.
\]
In either row of this table the two resulting heights are \(H_i(n)\)
and \(H_i(n)+2\), where
\[
 H_i(n)=K+(h+t)n+(r-h)[n\text{ odd}]-hP(n).                 \tag{2}
\]

| \(i\) | Endings | \(h\) | \(t\) | \(r\) | \(K\) |
|---|---|---:|---:|---:|---:|
| 0 | 1030, 1130 | 9 | 41 | 7 | 23 |
| 1 | 013322, 013222 | 23 | 71 | 23 | 37 |

**FINITE-EXACT profiles, all-width derivation.** Remove \(a\) from the
ending, leaving \(b\) and the fixed spine sites. Call the result \(D\).
The prefix beats all of \(D\). Compute \(h=H(D)\), \(t\) the number of
ordered two-path covers of \(D\) whose first path is nonempty and ends at
a loss for \(a\), and \(r\) the number of full paths beginning at such a
loss. An empty second path is allowed. Inserting \(a\) in the two-slot
covers gives \(K\) or \(K+2\). Listing the at most \(7!\) permutations
and cutting at all positions, retaining paths on each side, gives the table.

For the prefix alone with \(a\), the height is
\(1+n-[n\text{ odd}]-P(n)\) by weighted inversions. Indeed each win at
bit \(j>0\) sees total possible later weight \(2^j\), from the weights
\(2^{d-1}+[d=1]\) at distance \(d\). Subtract win-win pairs, exactly
\(P(n)\). This also gives \(0\le P(n)\le n\). The number of splits
with a nonempty second path starting at an apex win is \(n\), and the
number of prefix paths ending at a win is \([n\text{ odd}]\).
The [ordered join formula](chan-pak-binary-contact-windows.md) now gives
(2). Alternatively separate splits where the first slot meets \(D\)
and the second meets the prefix (contribution \(tn\)) from the two
noncrossing cases. For \(n>0\), both boards are strong. Apex \(a\)
beats the first site, both reach one another through \(a\to b\) and a
site beating \(a\) but beaten by \(b\), and the last site reaches \(b\).
The first seed at \(n=0\) is also strong.

There are two choices per growing site. Height grows on the binary scale.
The [moving-contact obstruction](chan-pak-moving-contact-bounds.md)
explains why the same edit cannot have four independent choices at
ternary scale. Here \(b\) loses to the entire variable prefix,
which permits the ordered join.

## 2. Two scales of binary approximation

For a nonnegative integer \(n\) put \(R(n)=\sum_{j\ge0}n_j2^{-j-1}\),
where \(j=0\) is the low bit. Then
\[
            |P(n)-nR(n)|=O(\log(2+n)).
\]
Indeed the terms above the diagonal in the product reproduce the
exponential weights. The remaining terms sum to at most one per digit,
and the adjacency bonuses have the same bound.

Split \(n=mU+m-1-\operatorname{rev}_w(V)\), where \(m=2^w\),
\(0\le V<m\), and reversal uses exactly \(w\) bits. Define
\[
 f=1-1/m-R(V),\quad x=U+f,\quad y=tm/h+V+1-R(U).
\]
Then \(n=mx\), \(R(n)=1-1/m-V/m+R(U)/m\), so
\[
                        H_i(n)=hxy+O(\log(2+n)).             \tag{3}
\]
This imports the [one-apex palindrome method](../05-knowledge/results/chanpak_one_apex_joint_subsquare_root_gap_and_dyadic_residue_20261210.md)
with a displaced second factor. The displacement restricts the usable
range of a single ending. The two intervals together remove that
restriction.

Choose \(c\in\{1,2\}\) and a power \(m=2^w\) so that the target
\(y_*=\sqrt{cX/h}\) lies strictly inside
\[
                  (tm/h,\ (t/h+1)m)
\]
with a fixed positive proportional margin. Indeed the necessary scale
intervals for \(X\) are \(2^j(t^2/h,(t+h)^2/h)\) with
\(2^j=m^2/c\), which ranges over consecutive powers of two. The overlap
is strict since
\[
     41^2/9 < 71^2/23 < 50^2/9 < 2\cdot41^2/9 < 94^2/23.
\]
Thus the intervals can even be shrunk slightly. In particular
\(m\asymp\sqrt X\).

Let \(B=2^s\asymp X^{1/6}\). Choose an integer \(S\) with
\(S+1\equiv0\bmod B\) such that
\[
            A=S+1+tm/h=2\sqrt{cX/h}+\Theta(B).
\]
There is room for three consecutive such choices, for instance by taking
the first three at least \(B\) above the indicated root. Impose
\(cU+V=S\). The low bits of \(V\) complement those of \(U\) for \(c=1\).
For \(c=2\), the lowest bit of \(V\) is one and the next \(s-1\) bits
complement the lowest \(s-1\) bits of \(U\). Hence
\(cf=R(U)+O(B^{-1})\) and \(cx+y=A+O(B^{-1})\).

Choose \(U\) by rounding
\[
           \frac{A\ \pm\sqrt{A^2-4cX/h}}{2c}.
\]
Set \(V=S-cU\). The square root has size
\(\Theta(X^{1/4}\sqrt B)=\Theta(X^{1/3})\).
We have \(U>0\) and \(0\le V<m\) by the scale margin. Moreover
\(cx-y\) differs from the chosen signed square root by \(O(1)\).
Using \(4cxy=(cx+y)^2-(cx-y)^2\), the error in the first square
is \(O(\sqrt X/B)\), and in the second \(O(X^{1/3})\).
This proves (1). Taking the target a sufficiently large constant
times \(X^{1/3}\) above or below \(X\) puts the pair on the requested side.

## 3. Prescribing the residue on the same near-target pair

Write \(z\) for an odd target residue and prescribe it modulo \(4M\).
The two ranges of digits at indices \(w+j,w-c-j\) in \(n\) coincide
for \(0\le j<s-c+1\). For \(c=2\) there is a fixed intervening zero.
These are indices counted from zero at the low end.

There is one ternary restriction to settle before varying this palindrome.
For ending 0 and \(c=1\),
\(n\equiv m(U+V+1)-1\bmod3\), by reversing the bits using \(2=-1\bmod3\).
Keep the low bit of \(n\) fixed across the three choices of \(S\).
To do so choose the sign of the square root to move \(V\) further into
the half of \([0,m)\) containing \(y_*-tm/h\). The motion of size
\(\Theta(X^{1/3})\) dominates the \(O(B)\) displacement of its center.
Since \(3\nmid mB\), (2) now gives every residue modulo three as \(S\)
varies. Choose the requested one. The subsequent equal-bit toggles
preserve it in this case.

Toggle the innermost pair together if necessary to match \(z\bmod4\).
All terms of \(P\) at distances beyond two vanish modulo four, while
distances one and two both have weight two. Terms with a third bit
cancel in mirrored pairs modulo four. The pair itself has distance one
or two and changes \(P\) by two modulo four. The affected indices are far
from the low end, and \(h\) is odd.

Leave \(d\) paired bits free, at depths \(4,\ldots,d+3\), with a margin
of two further paired bits at the outside. Starting from these \(d\)
bits set to zero in both copies, read their choices as
\(v=\sum_{j=0}^{d-1}2^j v_j\) in increasing depth. All changes to the
height are multiples of four. In fact the polynomial for the change
divided by four is
\[
       h\left(-P(v)/2-2^{8+c-3}v^2\right)+\sum_j l_jv_j     \tag{4}
\]
for integral \(l_j\). For a single paired change all external interactions
at distances one and two are doubled, giving divisibility by four.
For two pairs at depths \(4+i,4+j\), the two interactions on the same
side give the mixed coefficient of \(-hP(v)/2\). The crossed distances
are both \(8+c+i+j\), giving the square term in (4).
All other effects are unary.

For any nontrivial character of conductor \(Q\mid M\) with \(Q\nmid h\),
apply [the mixed-modulus estimate (4)](chan-pak-binary-contact-windows.md)
at conductor \(Q/\gcd(Q,h)>1\), allowing arbitrary linear twists. This
bounds its mean by \(2^{-\eta d}\) for an absolute \(\eta>0\) when
\(d\gg\log(2M)\). For \(Q\mid h\) the quadratic terms disappear. The
linear coefficients modulo \(Q\) are
\[
        (h+t)(2^{w+4+j}+2^{w-c-4-j})/4 .
\]
For \(h=23\) none vanishes, since 2 has odd order eleven modulo 23.
For \(h=9,\ c=2\) none vanishes modulo three. For \(h=9,\ c=1\)
all vanish modulo three, as already handled. Modulo nine at least
two out of each three consecutive coefficients are nonzero since
\(2\) has order six and the exponent differences advance by two.
In all nonconstant cases the product of the single-bit character means
is exponentially small. In the constant case the requested character
value agrees with the constant.

Fourier inversion therefore gives a solution for
\(d=\lceil C_0\log_2(2M)\rceil\) with \(C_0\) sufficiently large.
The trivial character supplies \(1/M\) and the constant characters
contribute nonnegatively, with total other error \(O(2^{-\eta' d})\).
For \(M\le X^\delta\) with sufficiently small absolute \(\delta>0\),
the free band and margins fit. All variants preserve \(S\), and change
the difference \(cx-y\) by \(O(2^d)\). The new product error is
\(O(X^{1/3}2^d+2^{2d})\). This proves the claimed residue version,
including both sides by a target shift of order \(M^C X^{1/3}\)
with a sufficiently large prefactor after decreasing \(\delta\)
if needed.

**FINITE-EXACT.** At \(X=10^{60}\), the second ending at address
\(11681555261568761761556056625854304841455594962233432542906\)
gives the lower height
\[
                X-218758600830110012597013917
                       \equiv 23\pmod{4\cdot27\cdot23\cdot61}.
\]
The checker counts both boards by the three-gap recurrence. This finite
example uses a 21-bit free band, with no claim that 21 suffices at
arbitrary moduli.

## 4. Two ordinary physical switches, including every Pollock correction

Stay with ending 0 and abbreviate \(H_0(n)=H(n)\). Consider a bit of
place value \(m=2^k,\ k\ge1\), initially unset. Write the two addresses
as \(n=2mp+s,\ n+m\), with \(0\le s<m\), \(p\ge1\) to retain the same
leading site. Put \(r=\operatorname{rev}_k(s)\), \(\epsilon(u)=u\bmod2\).
Then
\[
 \begin{split}
 H(n)&=H(s)+100mp-18pr-9P(p),\\
 H(n+m)-H(n)&=50m-9(p+\epsilon(p)+r+\epsilon(r)).             \tag{5}
 \end{split}
\]
Indeed the separating zero eliminates adjacency between the two fields,
and their cross weight in \(P(n)\) is \(2pr\). Setting that bit adds
the two binary addresses plus the two adjacency bonuses to \(P\).

Let \(E=F(a)=45a(3a+1)/2-1\), starting with \(a=3\) and iterating
\(a'=3a+1\). Then \(a\) alternates between 3 and 2 modulo four, so
\(E\equiv8\bmod18\). Take any \(k\equiv4\bmod6\) with \(m\ge E\).
Choose **any** \(r\in[0,m)\) and set
\[
                  p=(50m-E)/9-r-\epsilon(r).
\]
This is an even integer between \(4m\) and \(6m\). Therefore (5) is
exactly \(E\). Switching the suffix \(1030\to1130\) changes both
readings by precisely two. The two unmarked counts and their two
successors form this table on the same vertex set:
\[
 \begin{array}{c|cc}
    &1030&1130\\\hline
 n   &L&L+2\\
 n+m &L+E&L+E+2
 \end{array}
\]
It is the vanishing mixed difference that supplies the fourth corner.
The row switch touches \(a\), the column switch touches \(b\).
A pair of bits of the **same** apex has strictly negative mixed
coefficient by the [weighted cut formula](../05-knowledge/results/chanpak_all_contact_cut_response_and_no_induced_plus_two_20261209.md).
Thus the physical choice of the two directions matters. Compare the
[three matchings on the four letters](chan-pak-contact-tetrahedron.md)
for the stronger restrictions when the two bits at each growing site
vary freely. Section 6 uses matchings on the four *outputs* instead.

The first square already occurs at \(n=35,\ k=4\), even though the
sufficient bound \(m\ge E\) is much larger. The rows are
\(2000221030,2000221130\) and \(2200221030,2200221130\). Their heights
are \(1537,1539\) and \(2211,2213\). Keeping just the three individual
readings would miss the test of the two switches together.

### Exact inversion and scale separation

For the positive construction above, eliminating \(r\) gives
\[
 L=18p^2+2Ep+18p\epsilon(r)+H(s)-9P(p).
\]
In particular \(L=18p^2+2Ep+O(m)\) uniformly for \(m\ge E\).
Consecutive even \(p\)'s sweep a macroscopic interval with \(O(m)\)
placement error. This gives \(\Theta(m)\) distinct lower heights per
such scale since the derivative of the quadratic exceeds \(140m\)
on the stated range. An exact target \(L\) needs only a bounded number
of trials near the positive quadratic root, checking both possible
reversed suffixes. The error bound by itself cannot force equality.

**PROVED with a finite check.** Even allowing the switch in either
direction, within the family (5) there are no consecutive rungs at
\(a=3,10\) with lower counts \(L'=9L+\delta\), \(\delta=0,2\).
For the units bit the positive-direction change is \(48-9(p+\epsilon(p))\)
and neither sign works modulo 18. Otherwise (5) requires \(k\equiv4\)
or \(1\bmod6\) for signed changes \(+E,-E\) respectively.
For each \(r\), only the even \(p\) given by (5) or its predecessor
can work. We can even allow either \(1030\) or \(1130\) independently at both levels. The equality \(L'+j'=9(L+j)+\delta\) for \(j,j',\delta\)
in \(\{0,2\}\) requires \(L'-9L\in\{-2,0,2,16,18,20\}\).
For \(k=1,4,7,10,13\) the checker enumerates all such \(p\ge1\)
and compares the **lower** endpoints after allowing the sign.

| \(E\) | Distinct lower heights in these levels | Minimum | Maximum |
|---:|---:|---:|---:|
| 674 | 18718 | 1537 | 37343934701 |
| 6974 | 18692 | 128979 | 37917296851 |

No requested match occurs. For all remaining levels \(k\ge16\),
\(E<m\) for both rungs and \(4m<p<6m\) in either orientation.
By (2) both heights lie between \(300m^2\) and \(700m^2\).
At the same level the ratio is too small, and between different
levels the ratio is at least \(64\cdot300/700>9\) with room for
the largest additive adjustment. The first large level also exceeds nine times
the largest tabulated value plus twenty. This proves the exclusion.
It concerns flipping a prefix bit for the correction with (2)'s
first ending. It permits a different prefix address at each rung.

## 5. What remains possible at the common height

Dropping the additional prefix-bit correction, there are unbounded
families of actual \(+2\) pairs at both ends of either transition.
For \(k\ge5\) set \(x=2^kA+B,\ y=2^k(9A)+B\). Then
\[
                   H(y)=9H(x)+\delta
\]
for \((A,B,\delta)=(1001,8,0),(463,7,2)\).
The slopes cancel since the two low fields coincide, by the same
separated-field calculation as in the [last-win identities](chan-pak-last-win.md).
The remaining difference is \(9(9P(A)-P(9A))-8H(B)\), giving
\(3384-8\cdot423=0\) and \(2538-8\cdot317=2\). The two digits use
different families of parents.

An exact common-height inverse for either row of (2) is also available.
Take \(m=2^k\) the first power of two strictly exceeding \(\sqrt X\)
for a positive integer target \(X\) (a larger power also works). For
each \(0\le s<m\), write \(n=mA+s\), \(r'=\operatorname{rev}_k(s)\).
Then
\[
 H_i(n)=H_i(s)+((h+t)m-hr')A
      -h\left(P(A)+\epsilon(A)[s\ge m/2]\right).
\]
At a hit \(A\le X/(tm)\), using \(H_i(n)\ge tn\).
The subtracted term is nonnegative and strictly smaller than the
slope, since \(h(m/t+1)<tm\) for the two profiles and \(m\ge2\).
Thus only the ceiling of \((X-H_i(s))/((h+t)m-hr')\) need be
checked for each suffix. This costs \(O(\sqrt X)\) address tests,
and decides the quotient exactly for this family. It can return
the empty set.

## 6. The hidden fourth value and the square-sum test

The two switch positions label the four vertices by
\(\mathbb F_2^2\). Label every edge of \(K_4\) by the XOR of its two
endpoints. Each nonzero label gives a perfect matching, and including
the diagonal makes the XOR table a Latin square. A single switch
labels each of the two side matchings. On the third matching both
endpoint sums equal \(2L+E+2\), exactly the vanishing mixed difference.
Thus the first three values determine the fourth **once this equality
has been proved**. The Latin table alone has no information about the
counts.

As in the [square-sum test](chan-pak-square-contact-23.md), join two
heights if they sum to a perfect square. There is an exact change
between the first two rungs and the third.

**PROVED with a finite inverse check.** With \(L=H(n)\) from ending 0,
at \(E=674,6974\) no matching of two square-sum edges is possible.
At \(E=65564\) a diagonal matching occurs on an actual physical square.

* The vertical sums differ by four, impossible for two positive squares.
* The diagonal sums are both \(E\bmod4\), since \(L\) is odd.
  The first two rungs have \(E\equiv2\bmod4\).
* For two horizontal squares we need \(L=2u^2-1\) and
  \((v-u)(v+u)=E/2\). At 674 the only candidate is 56447. At
  6974 the candidates are 46817 and 6076097. The exact inverse
  above returns no address in all three cases. At 65564 the
  integer \(E/2\) is two modulo four, impossible for a difference
  of squares.

For the third rung take \(n=2019755\) and switch down by \(2^7\).
The actual table is
\[
 \begin{pmatrix}
  85824625&85824627\\
  85890189&85890191
 \end{pmatrix},
 \qquad
 85824625+85890191=85824627+85890189=13104^2 .
\]
Both readings in each column use the same suffix. This identifies
a matching of the four counts, without an implication for a Hamiltonian
path of the square-sum graph on a full interval.

## 7. A cube-root window with an exact sevenfold companion

The independent [change of marked vertex](chan-pak-remarking-23-and-seven.md)
recovers (2) for ending 0. It also gives two additional profiles that
together admit the same approximation argument. Here the edit is internal
to a marked core.

**PROVED, using the finite A and B profiles in that note.** For every
large \(X\), on either requested side we can realize **all three**
\[
                         p,\quad p+2,\quad 7p
\]
by strong tournaments, with \(p,p+2\) on that side of \(X\) and \(7p\)
on that side of \(7X\), and \(|p-X|\ll X^{1/3}\). The first two boards
differ by one arc. We may also prescribe \(p\equiv z\bmod M\) for odd
\(z\), provided \(7\nmid M\) or \(z\equiv5\bmod7\), with the same
\(O(M^C X^{1/3})\) convention as in section 3.

Use (2) with \((h,t,r,K)=(29,91,29,49)\) and \((77,371,77,215)\).
The ordinary profiles for the upper readings have only \(K\) increased
by two, and those for the sevenfold boards have all parameters scaled
by seven. The two scale intervals overlap and cover every phase by
\[
 \frac{91^2}{29}<\frac{371^2}{4\cdot77}<
 \frac{120^2}{29}<2\frac{91^2}{29}<\frac{448^2}{4\cdot77}.
\]
The factor four is an allowed dyadic rescaling of the second interval.

Apply sections 2 and 3. Only the exceptional conductors dividing \(h\)
need checking. For the first profile, \(120\) is a unit modulo 29.
For the second, \(448\) is a unit modulo 11 but vanishes modulo seven.
Thus the nonconstant character tests reduce to a unit times
\(1+2^{8+c+2j}\) modulo 29 or 11, including the conductor 77 after
cancelling seven. The expression cannot vanish at two consecutive
indices, since the power changes by a factor four. This gives exponential
decay by taking the product over the independent bits. The remaining
characters are constant modulo seven on the second profile, where
\(p\equiv215\equiv5\bmod7\). Their phase agrees with the requested
residue under the stated hypothesis. This proves the uniform version.
The restriction on \(M,z\) is for this two-profile covering argument.
The first profile alone has no such restriction on its own range.

The checker recomputes the profiles from the marked adjacency masks,
checks both dilation choices for each profile, and tests placement with
\(p\equiv23\bmod 4\cdot11\cdot29\cdot61\) in all four cases.

**OPEN.** The contact pairs give sub-square-root placement for the
ordinary count and arbitrary finite residue control. They do not
prove the existence of a hit for a prescribed integer. The first
family alone misses 27 since \(H(0)=23\) and \(H(n)\ge 41n\) for
positive \(n\). The second begins at 37. This leaves the general
Chan–Pak conjecture open.

**Reproduction.** The [checker](../04-computation/experiments/chan_pak_23_pollock_contact_squares.py)
enumerates the core profiles and tests both readings by path counts,
the square enumeration against direct changes for the first eight bit
positions above units on bounded prefixes, all small levels in the
exclusion, boundary choices at 24 Pollock rungs, the exact inverse on
addresses through 255, and the placement construction on 640 inputs
and four large congruence examples. It also tests the three square-sum
obstructions and the diagonal example.

    python3 -B 04-computation/experiments/chan_pak_23_pollock_contact_squares.py
