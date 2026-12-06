# 27 as a universal Collatz tunnel, and three different 1/3–2/3 cuts

## 1. Prepend a difficult finite history to *any* Collatz tail

Use the odd-to-odd map \(U(x)=(3x+1)/2^{v_2(3x+1)}\), and fix a legal word of \(k\) exact division counts on one odd start \(x_0\). If their sum is \(A\), write \(y_0=U^k(x_0)\). The [earlier adaptive tournament wedge](../simplex_tournament_mod18_20261205/COLLATZ-ADAPTIVE-TOURNAMENT-WEDGE.md) stores the word and its affine translation exactly. Here is a new use of its image, allowing a simultaneous 3-adic guard: for every \(s\ge0\), on the entire ray
\[
x=x_0+2^{A+1}3^s t,\qquad
U^k(x)=y_0+2\cdot3^{k+s}t,\qquad t\ge0.
\]
Every division count is unchanged: after the \(j\)-th jump the increment is \(3^{j+s}2^{A+1-A_j}t\), even all the way through \(j=k\), so all prescribed endpoints stay odd.

**Universal tunnel lemma.** For every positive odd \(n\) coprime to 3, there are arbitrarily large \(x\) on this very ray with \(U^{k+1}(x)=n\). Indeed choose \(a\ge1\) with
\[
2^a n\equiv 3y_0+1\pmod{3^{k+s+1}} .
\]
Both sides are units. Two is a primitive root modulo every positive power of 3: it has order two modulo 3 and \(v_3(4^j-1)=1+v_3(j)\), giving order \(2\cdot 3^{m-1}\) modulo \(3^m\). Thus \(a\) exists in one exponent class and can be made arbitrarily large. The odd integer \(y=(2^a n-1)/3\) agrees with \(y_0\) modulo \(3^{k+s}\), and, being odd, agrees modulo \(2\cdot3^{k+s}\). For large \(a\) it gives a nonnegative \(t\) in the display. Its next odd jump is exactly \(n\). The same proof works for \(3x-1\) with the obvious sign change and the same exponent period.

In particular full Collatz convergence on *any one* such guarded cylinder is **equivalent** to Collatz convergence everywhere: odd multiples of 3 enter the unit lanes after an odd jump, and even inputs first halve. This does not follow from having certified just the first drop on the cylinder. A counterexample anywhere would acquire infinitely many ancestors with this exact prescribed history, even if the history has a certified descent of its own. This is an exact explanation of why a hard early example can provide a universal entrance without making the unknown tail easier.

### Two controls on 27

* Short, with a literal macro target: \(27\to41\to31\) has division counts \(1,2\). On \(x=27+16t\) it gives \(31+18t\). Impose \(t\equiv0\bmod81\), keeping \(x\equiv27\bmod81\) and thus \(v_3(x)=3\). From this guarded ray the first two odd jumps grow above the start, yet the third can land on **any prescribed odd unit \(n\)**, by choosing \(2^a n\equiv94\bmod3^7\), with \(a\) chosen large. For arbitrarily large \(x\), the third is the first odd-to-odd retreat, to \(n\). In particular the link 27 to 31 is a real integer trajectory, not deduced from Frobenius.
* Long, retaining the pain point: the verified 27 history first retreats to 23 after 37 odd jumps, 59 halvings, or 96 ordinary operations. For replay the division counts are
\[
1,2,1,1,1,1,2,2,1,2,1,1,2,1,1,1,2,3,1,1,2,1,2,1,1,1,1,1,3,1,1,1,4,2,2,4,3 .
\]
Here \(A=59\), every proper odd prefix has \(3^j>2^{A_j}\), and the final slope is below one. Hence \(27+2^{60}t\mapsto23+2\cdot3^{37}t\) has the same first retreat at 96 operations for every \(t\ge0\). A single further odd jump can still land on any prescribed odd unit, with the exponent selected by \(2^a n\equiv70\bmod3^{38}\). Requiring \(t\equiv0\bmod81\) keeps exact \(v_3(x)=3\); the selector modulus increases to \(3^{42}\) but the tunnel survives.

## 2. One deeper digit and two exact-depth digits, at every layer

For a target \(n\) as above, a predecessor \(x=(2^a n-1)/3\) has \(v_3(x)\ge r\) precisely when \(a\equiv a_0\bmod L_r\), with \(L_r=2\cdot3^r\). Under lifting from \(3^{r+1}\) to \(3^{r+2}\), the three exponents \(a_0+jL_r\), \(j=0,1,2\), give **all three** digits of \(x/3^r\bmod3\), in cyclic order. In fact \(2^{L_r}=4^{3^r}\equiv1+3^{r+1}\bmod3^{r+2}\). One exponent continues to a deeper root and two stop at exact depth \(r\), with opposite nonzero digits. This is a literal local \(1/3:2/3\) split on **legal addresses**, not a probabilistic claim about Collatz tails.

The least positive exponent giving exact \(v_3=r\) is always at most \(4\cdot3^r\); either the first positive representative works or adding \(L_r\) works. This is sharp by taking an odd \(n\equiv2^{-L_r}\bmod3^{r+2}\): the first representative is \(L_r\) and gives a deeper root. At \(r=3\) the sharp target can be \(n=163\), whose least exact-depth exponent is 108. For the target 41, the three trial exponents \(1,55,109\) respectively give \(x/27\equiv1,2,0\bmod3\); the first \(x\) is 27. In particular for every fixed \(r\ge1\), convergence on the exact stratum \(v_3(x)=r\) for odd \(x\) is already equivalent to Collatz.

## 3. Why 27's Frobenius triple is different from the 343 triple

The [level-11 curve](https://www.lmfdb.org/EllipticCurve/Q/11/a/3) has \(a_3=-1\), so Frobenius at 3 acts on \(E[2]\) with irreducible characteristic polynomial \(z^2+z+1\) over \(\mathbb F_2\). It cycles the three nonzero 2-torsion points and cubing fixes all of them. Since \(\#E(\mathbb F_{27})=20\), the full group is \(C_5\times C_2^2\), not \(C_{20}\); the \(C_5\) is already rational over \(\mathbb F_3\). Frobenius at 3 on these twenty points has **five fixed points and five three-cycles**.

The [31 calculation at 7](LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md) has the same extension degree but a different new factor. The group over \(\mathbb F_{343}\) is \(C_{10}\times C_{31}\), of squarefree order, and Frobenius at 7 fixes the first subgroup and acts by 25 of order three on the second. It has **ten fixed points and 100 three-cycles** on the 310 points. This is the fixed 31-torsion line of cubic Frobenius, not a second line of new 31-torsion (the other multiplies by 2 after cubing). The Collatz Hensel relay is a translation on three local choices; the torsion relay is an actual linear three-cycle on nonzero points. Marking one element splits either three-cycle into 1+2, but that mark is not a Frobenius invariant of the cycle itself. Modulo 11, the cubic determinant still doubles but the two eigenvalues are 5 and 7, so the fixed-line interpretation fails there. The proof of the tunnel uses the full ternary digit, not just the period label.

## 4. Geometric balance fails at the fixed cuts and is restored by a movable cut

In the [ternary cut chart](FIBONACCI-FROBENIUS-BIT-AND-THE-TERNARY-CUT-TREE.md), rescale any Farey-neighbor interval with endpoints of denominators \(b,d\) (in chart order); put \(r=d/b\). The length fraction from the first endpoint to the image of \(1/(j+1)\) is \(r/(r+j)\), by the difference-of-fractions formula for the weighted mediant. The fixed probes \(1/3,1/2\) are \(j=2,1\). At least one is \(1/3\)-balanced **iff \(1/2\le r\le4\)**. Already the twice-left chart has \(r=5\), with fractions \(5/7,5/6\); both fail. Even the middle *cell* of the three-way cut has relative length \(r/((r+1)(r+2))\le3-2\sqrt2<1/3\). Coordinate fractions and physical length fractions are different.

Swap the endpoints if needed so \(r\ge1\). Choose \(j\) a power of 2 within factor \(\sqrt2\) of \(r\) (compare the square of \(r\) with \(2j^2\) between adjacent dyadic choices). This gives the sharper guaranteed split
\[
\frac{1}{1+\sqrt2}\ \le\ \frac{r}{r+j}\ \le\ \frac{\sqrt2}{1+\sqrt2}.
\]
The bound is sharp over all Farey-neighbor intervals for this endpoint-weighted family: take coprime positive \(b,d\) with \(d/b\to\sqrt2\), for which Bézout supplies interval endpoints in \([0,1]\); at the limit even allowing every positive integer \(j\), the best options are 1 and 2. This is a pointwise balance theorem for moving cuts on interval length. It does not turn the probe into an available comparison of two fixed elements in an arbitrary poset.

## 5. The p²qr balance: which measure, and which symmetry?

The [prior divisor disk](../tournament_divisor_cubical_curvature_20261202/README.md) has ten proper nontrivial divisors, the \(F=U+S\) ledger \(10=3+7\), and positive interior curvature at precisely \(pq,pr\). The full divisor grid \(C_3\times C_2\times C_2\) is literally four sites per repeated-prime level, so an extreme-level cut is \(1/3:2/3\). Delete the bottom and top and the histogram becomes \(3,4,3\). Neither repeated-prime threshold is now balanced: they split \(3:7\) and \(7:3\). One spare coordinate restores exact half: keep the three sites with exponent of \(p\) zero and two of the four middle sites, chosen by exponent of \(q\) zero.

There is also a *genuine random-linear-extension* calculation, a different measure from uniformly sampling divisors. The poset has 2,452 linear extensions and 24 incomparable pairs, of which **11** are \(1/3\)-balanced and exactly three are fair. For a finite replay, encode each triple \((a,b,c)\in[0,2]\times[0,1]^2\); on order ideals set \(d(\varnothing)=1\), then add \(d(S)\) to \(d(S\cup\{v\})\) whenever all predecessors of \(v\) are in \(S\). To count \(u<v\) add the predecessor relation \(u\to v\) before running the same recurrence. The smaller of the two orientation counts has histogram
\[
25^{(2)},96^{(2)},272^{(4)},444^{(4)},768^{(1)},964^{(4)},991^{(4)},1226^{(3)} .
\]
Removing the mandatory extreme elements does not change any counts. The interior curvature twins \(pq,pr\) are precisely the middle of the three fair pairs \((q,r),(pq,pr),(p^2q,p^2r)\), by the order-preserving exchange of \(q,r\). In contrast the two positive **boundary** curvature sites \(qr,p^2\) are the unique 768 pair, with minority probability \(192/613<1/3\). Divisor complement exchanges this pair but also reverses the order; both reversals cancel, so it preserves the event rather than taking it to its complement. This explains why the two kinds of twins behave differently.

The [general 1/3–2/3 work](https://arxiv.org/abs/2609.30888) concerns a fixed pair in uniform linear extensions; the [Kahn–Saks result](https://arxiv.org/abs/2609.30895) identifies nearly uniform insertion as one possible large-width configuration. An exact elementary version explains the quantifier gap: conditional on any linear extension of the other elements, one new element inserts uniformly over a contiguous set of available slots. If at least two slots exist, one can pick a comparison giving a balanced split **on that conditional chart**. The comparison may depend on the observed extension, so this does not prove a common unconditional comparison. The divisor calculation above succeeds for a specific pair because its actual symmetry exchanges the two outcomes. Similarly, the universal Collatz tunnel provides a selector into a tail, not a proof of its convergence.