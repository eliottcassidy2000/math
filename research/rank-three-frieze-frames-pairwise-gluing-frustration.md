# Three rank-three frieze frames: all paired gluing tests pass, but the common cut has a gap

Interpret MC3 here as weighted rank-three Max-Cut, following [Hadamard's marked frieze/Gram construction](https://github.com/eliottcassidy2000/math/blob/2f1bc0082ab8429e96317d06114f954bc50d55e3/research/marked_frieze_wedge_mc3_rational_gram_and_quantifier_transfer_20261215.md) and the [ITCS rank-three Max-Cut formulation](https://drops.dagstuhl.de/storage/00lipics/lipics-vol325-itcs2025/html/LIPIcs.ITCS.2025.63/LIPIcs.ITCS.2025.63.html). This is a finite gluing obstruction with an explicit positive-integer-weight gap, not a proof about an unidentified MC3 conjecture or a hardness transfer.

## Every two charts agree; the three cannot

A, B, C have orthonormal ordered directions
\[
 A=(x,y,z),\qquad B=(x,y,z_B),\qquad C=(x,y_C,z).
\]
B and C also share v, with the requested frame reads
\[
 v_B=(3y+4z_B)/5,\qquad v_C=(3y_C+4z)/5.
\]
On A/B request the missing reflection \(z_B=-z\), and on A/C request \(y_C=-y\). The B/C comparison asks their two definitions of the shared v to agree.

Each pair of charts is feasible. On A/B take \(v=(3y-4z)/5\); on A/C take \(v=(-3y+4z)/5\). With only B/C, take \(y_C=y,z_B=z\). Every individual Gram table is rational and rank three. But across all three the first two requests give opposite values of v, which is a unit vector. Even the determinant-sign check around the triangle is insufficient: the two reflections have positive composite determinant, and the closing identity also has positive determinant, but their product rotates the shared plane by \(\pi\). Passing the parity test does not make the product the identity. With the individual Gram tables treated as exact, the equality of the shared v actually forces both bits to be unreflected.

## Compile to one positive-integer weighted graph

Use six anchors \(x,y,z,z_B,y_C,v\). Impose each prescribed dot product by its own pair probe as follows; omit duplicate requirements on the same pairs. For a target c place direct weight w and two probe arms a,b. With \(h^2=a^2+b^2+2abc\), \(w=ab/h\), minimizing over the probe gives cut deficit from that gadget's individual maximum of
\[
 \frac{(\sqrt{a^2+b^2+2a b\, \langle u,v\rangle}-h)^2}{4h}
 \ \ge\ \frac{a^2 b^2}{h(a+b+h)^2}(\langle u,v\rangle-c)^2 .
\]
This follows by optimizing the probe opposite the vector \(au+bv\) and rationalizing the square difference. Hadamard's general gadget gives this identity, and the needed integer parameters here are:
\[
\begin{array}{c|rrrr|c}
c&a&b&w&h&\text{individual cut maximum}\\\hline
0&15&20&12&25&36\\
3/5&153&170&90&289&324\\
4/5&703&740&380&1369&1444
\end{array}
\]
There are eight zero-dot gates, two \(3/5\) gates and two \(4/5\) gates. Include the two unit-weight antipodal edges \(y,y_C\) and \(z,z_B\). Thus this is an 18-vertex graph with sum of individual maxima 3826.

It has a universal **cut loss at least \(49/51\)** from that sum. To prove this, use only the six disjoint loss terms associated with v and the two reflection requests. For the first shore, let \(d_B,d_C\) be the two \(3/5\) probe-gate deficits and \(d_y\) the antipodal edge deficit, so \(\|y+y_C\|=2\sqrt{d_y}\). Both \(v\cdot y\) and \(v\cdot y_C\) are supposed to equal \(3/5\). Since \(|v\cdot(y+y_C)|\le\|y+y_C\|\), the preceding inequality with \(\kappa=25/4\) gives
\[
 6/5\le \sqrt{d_B/\kappa}+\sqrt{d_C/\kappa}+2\sqrt{d_y}.
\]
Cauchy–Schwarz forces \(d_B+d_C+d_y\ge (6/5)^2/(2/\kappa+4)=1/3\). On the other shore use the \(4/5\) inputs and \(d_z\); here \(\kappa=25\), so its deficit is at least \((8/5)^2/(2/25+4)=32/51\). The terms are disjoint, hence total deficit at least \(1/3+32/51=49/51\). Taking all axes unreflected gives cut 3824, so the actual optimum lies in \([3824,3826-49/51]\); the exact optimum is not asserted.

The methods require only dot products and the shared marked vectors, not an illicit absolute frame. The gap estimate even works in higher ambient dimension; the realizations of every two-chart subsystem already fit in dimension three. It is the nonlocal loop of marked demands, rather than an ambient-rank shortage, that obstructs gluing.

## What transfers to the original comparison effort

A scalar \"same Gram\" read cannot distinguish a mirror. Marking a reflection sign distinguishes it locally, but on an overlap cycle the product must still be checked as an actual transport, not as a determinant sign only. The equality of a single shared vector detects the \(\pi\)-rotation here. In [the integral determinant-frame model](eighth-wedge-zero-count-factoring-and-frieze-quantifiers.md), a unit frame similarly keeps ordered coordinate transports available; having independent local frames is not the same as having one global frame. In the released Roth source, this points to a test for overlap coherence, not permission to change the axis weights, the selected prime, or allowable outer payloads.

[Replay](../experiments/rank-three-frieze-frames-gluing-gap.js) checks the rational pair constraints, each two-chart witness, the integer weights, and the gap arithmetic. No numerical optimizer is used to claim the lower bound.
