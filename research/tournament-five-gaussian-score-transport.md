# The Gaussian chart and the 125 score states of five-vertex tournaments

**PROVED with finite-exact checks.** The 125-vertex Lee chart with
steps \(1,57\) has a bijection to the reduced outdegree states of
five-vertex tournaments. The quarter-turn becomes scalar doubling,
so the half-turn becomes reversal. Among all such bijections, the
least sum of projected flip distances over the 250 chart edges is
**375**, attained with 125 edges of cost one and 125 of cost two.
The quarter-turn on scores cannot act on the twelve tournament
isomorphism classes with reversal as its square.

## Which information survives?

Orient the ten edges of \(K_5\), with no ties, and take outdegrees
\(d_i\). Since \(\sum d_i=10\), we obtain a state in
\[
 V=\{v\in\mathbf F_5^5:\textstyle\sum v_i=0\}/\langle\mathbf1\rangle,
 \qquad |V|=5^3.
\]
This is also the critical group of \(K_5\). On integral vectors of
sum zero, reduction onto \(V\) has kernel the image of the Laplacian
\(5I-J\), where \(J\) is all ones. Indeed an element of the kernel
has form \(5w+c\mathbf1\), with \(c=-\sum w_i\).
Subtracting two from every outdegree gives a sum-zero lift.
Reversal \(d\mapsto4\mathbf1-d\) induces \(v\mapsto-v\).

Join two states if **some** representing tournaments differ by
one arc flip. This gives the Cayley graph with twenty steps
\(e_i-e_j,\ i\ne j\). Each ordered pair can be used at any
represented state. If its edge points the wrong way inside a strongly
connected component, reverse a directed cycle through it. Between
components reverse the entire outgoing cut separating them in
component order. The former preserves every score. For an outgoing
side of size \(r\) the latter changes scores by \(r-5\) on that
side and \(r\) elsewhere, preserving the state. Thus all root steps
are available, and since they generate \(V\), all states occur.
A projected walk may change representatives at every step.

**FINITE-EXACT.** Permuting the five labels gives six profiles,
represented by the least sorted string after adding a common
residue. Enumerating all \(2^{10}\) orientations and all \(5!\)
permutations gives the following counts. Self-converse means fixed
by reversal up to isomorphism.

| Profile | States | Classes | Self-converse classes | Labeled tournaments | Doubled profile |
|---|---:|---:|---:|---:|---|
| 00000 | 1 | 1 | 1 | 24 | 00000 |
| 00014 | 20 | 3 | 3 | 280 | 00023 |
| 00023 | 20 | 3 | 1 | 120 | 00014 |
| 00113 | 30 | 2 | 0 | 240 | 00122 |
| 00122 | 30 | 2 | 2 | 240 | 00113 |
| 01234 | 24 | 1 | 1 | 120 | 01234 |

Any permutation of classes squaring to reversal commutes with
reversal, hence preserves the self-converse locus. A lift of scalar
doubling must exchange 00014 and 00023, whose self-converse counts
differ. The same failure occurs for 00113 and 00122. Thus retaining
the tournament class is strictly more information than retaining the
score profile.

## An optimal quarter-turn equivariant bijection

The quotient \((x,y)\mapsto x+57y\bmod125\) sends the rotation
\((-y,x)\) to multiplication by 57 since \(57^2=-1\bmod125\).
Write
\[
 j=T(a)+5T(b)+25T(c)\pmod{125},\qquad
 T=(0,1,57,-57,-1)
\]
indexed by \(0,1,2,3,4\). The digits are unique by successive
reduction modulo five. Since \(57T(a)=T(2a)\bmod125\), the
quarter-turn doubles each digit.

Represent \((x,y,z)\) in \(V\) by \((x,y,z,-x-y-z,0)\).
Take \(A=(0,0,1), B=(0,1,2), C=(4,1,1)\) in these coordinates.
Define
\[
 \Phi(j)=aA+bB+\big(c-a[\,b^2=-a^2\,]\big)C.
\]
This triangular digit change in a basis is bijective, with
\(\Phi(57j)=2\Phi(j)\). It does not preserve addition, as the
two groups have distinct exponents.

Pair each \(+1\) edge with its rotated \(+57\) edge. Any
equivariant bijection sends their differences to \(v,2v\).
The two cannot both be one-flip roots, because doubling exchanges
profiles 00014 and 00023. Their distances therefore sum to at
least three. For the displayed map a \(+1\) difference has form
\(A+\beta B+\gamma C\). Only the low two digits affect
\((\beta,\gamma)\), as increments of 25 in the input add \(C\)
to both ends. The 25 low pairs give

| \(\beta\) | \(\gamma\) at cost one | \(\gamma\) at cost two |
|---:|---|---|
| 0 | 0,4 | none |
| 4 | 1 | 3,4 |
| 3 | 1,4 | 0 |

Each entry at cost two is twice a root. Doubling it gives a negative
root. Hence the lower bound \(125\cdot3\) is attained. Of the
horizontal edges, 85 cost one and 40 cost two. The vertical counts
are reversed. The score graph has distance layers \(1,20,80,24\)
from zero and diameter three. This is not a Lee isometry.

## A twelve-count that depends on the choice of coordinates

Read the four costs around the square \(j,j+1,j+58,j+57,j\),
the horizontal steps of its eight-cycle after inserting the four
spokes of the generalized Petersen lift. In the chosen frame
**twelve** ordered words occur. The half-turn shifts the word
by two positions. Only four words are fixed, whereas eight of the
twelve tournament classes are self-converse.

Moreover another equally optimal bijection realizes **all sixteen**
words. Keep \(A\), replace \(B,C\) by \((0,2,4),(2,0,1)\), and
use last coefficient \(c+a h(ba^3)\), where \(h=(0,4,3,3,0)\)
in residue order. This is again triangular and equivariant.
The count of twelve is thus specific to the chosen bijection.

**FINITE-EXACT.** The [checker](../04-computation/experiments/tournament_five_gaussian_score_transport.py)
constructs the existential quotient from every labeled arc flip,
checks the Cayley description, and independently measures distances by
breadth-first search. It checks all 125 vertices, 250 edges and 125
squares for each bijection.

    python3 -B 04-computation/experiments/tournament_five_gaussian_score_transport.py
    python3 -OB 04-computation/experiments/tournament_five_gaussian_score_transport.py
