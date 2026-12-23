# The two even words in the alternating-group example

**PROVED.** An affinely marked five-tournament is equivalent to a
binary matrix of a specific kind, with a fivefold identification.
The possible binary ranks are \(0,2,4\), with \(1,15,36\) types
respectively. The 36 types moved by converse admit coordinates
\[
     \{\text{six affine markings}\}
        \ \times\ \{\text{one of two conjugate directions}\}
        \ \times\ \mathbf F_4^\times .
\]
The middle choice is a choice in the fiber of the first. This is a
second realization of the six markings, on a projective set of five
names. Comparing it with the original named set requires a bijection
between the two sets of five.

The group that gives the lower-bound example after Theorem 6.2 in
Claude, *Graph Isomorphism in Time* \(n^{O(\log n)}\), December 2026,
p. 14, can be realized on precisely the words before the fivefold
identification. Its alternating-section count there is exactly two.
The identification changes the available symmetries substantially.

## The group before quotienting

Use the [phase-square bijection](tournament-five-gaussian-phase-squares.md).
Let
\[
  W=\{w\in\mathbf F_2^5:\sum_iw_i=0\},\qquad
  C=\langle j\mapsto j+1\rangle .
\]
The 52 types are the simultaneous shift orbits \(W^2/C\). Converse
reflects both words, and the square root \(S\) of converse exchanges
the words and multiplies the site indices by \(-2\bmod5\). This
construction first normalizes the product of the five midpoint phases
and then adjusts the second binary digit so that both words are even.

Permuting the five sites acts faithfully on \(W\) since the weight-two
words distinguish every site permutation. In particular this gives
\(A_5\leq{\rm GL}_4(2)\). In the paper's Definition 6.1,
\(\lambda(G,p)\) counts successive sections \(H/N\simeq A_5\) in
a descending chain for which \(N\) is transitive on \(p^H\) and
the kernel on this orbit lies in \(N\). For every \(r\ge1\), on
\(W^r\) one has
\[
          \lambda((W\rtimes A_5)^r,p)=r=\tfrac14\log_2|W^r|.
\]
Remove the \(A_5\)'s one at a time, retaining all translations.
Every group still acts transitively and faithfully. Conversely
\(60^\lambda\) divides the group order, whose 5-adic valuation
is \(r\). The tournament setting uses \(r=2\).

Inside \((W\rtimes A_5)^2\) the normalizer of the common shift
has order 50. An element normalizing it fixes its unique common
fixed vector zero, so both translations vanish. On each track
the site permutation must take the generator to the same power
\(u\). It therefore has the form \(j\mapsto uj+b\) with independent
offsets but the same multiplier. Even permutations have precisely
\(u=\pm1\), giving \(5^2\cdot2\). Allowing both site parities and
track exchange gives \(5^2\cdot4\cdot2=200\), including \(S\).
These calculations concern the indicated normalizers. They do
not rule out other permutations of the quotient. In particular,
one must not transport the two transitive \(A_5\) losses across
the quotient by assumption.

## Two binary square matrices

Write \(F=\mathbf F_2[\omega]\) with \(\omega\) a primitive fifth
root of unity. Its degree is four since 2 has order four modulo 5.
The minimal polynomial is \(1+X+X^2+X^3+X^4\). Evaluation
\[
        w\longmapsto \sum_{j=0}^4 w_j\omega^j
\]
identifies \(W\) with \(F=\mathbf F_{16}\). The only nonzero
five-bit word in the kernel on the whole space is the all-ones
word, of odd weight. Shift is multiplication by \(\omega\).
Write \(\mu_5=\langle\omega\rangle\), \(K=\mathbf F_4\subset F\),
and \(\bar x=x^4\). Then
\[
 W^2/C=F^2/\mu_5,\qquad
 S[x,y]=[y^8,x^8],\qquad S^2[x,y]=[\bar x,\bar y].
\]
Indeed \(8\equiv-2\bmod5\), and \(64\equiv4\bmod15\).
Every nonzero pair has a direction \(s=y/x\in\mathbf P^1(F)\),
using infinity when \(x=0\). Above each direction are three
points since \(F^\times=\mu_5\times K^\times\).
There is also one zero pair.

**A five by five circulant.** For finite \(s\), take the unique
even word \(w\) evaluating to \(s\) and put \(B(s)_{ij}=w_{j-i}\)
with subscripts modulo five. Then
\(B(\bar s)=B(s)^\top\). The circulant has binary rank four for
\(s\ne0\), since its shifts span \(W\) by the degree-four minimal
polynomial. Besides infinity, exactly four directions give symmetric
circulants. The other twelve matrices form six transpose pairs.
Exactly four of the twelve are tournament adjacency matrices,
with diagonal zero and one bit from each of the pairs
\(\{1,-1\},\{2,-2\}\). In the other eight, just one pair is
asymmetric and the diagonal bit is one. This matrix retains only
the direction. It loses the threefold choice above it.

**A four by four binary matrix.** Expand \(x=a+b\omega,\ y=c+d\omega\)
with coefficients in \(K\). Regard
\[
            M=\begin{pmatrix}a&b\\c&d\end{pmatrix}
\]
as a binary linear map on \(K^2\), choosing a binary basis of \(K\).
Simultaneous multiplication by \(\omega\) acts on \(M\) on the
right by a matrix of order five and determinant one, because
\(\omega\bar\omega=1\). Thus the equivalence relation on this
set of \(4\times4\) binary matrices is explicit. Its binary rank
is twice the rank over \(K\). The invariant
\[
       D=x\bar y+\bar x y=(\omega+\bar\omega)\det M\in K
\]
vanishes precisely at the zero pair and above directions in
\(\mathbf P^1(K)\). These directions give \(5\cdot3\) rank-two
points. They are all fixed by converse because every such pair
can be scaled by \(\mu_5\) into \(K^2\). The remaining
\(12\cdot3\) points have rank four and are moved by converse.
For each nonrational direction, scaling the pair by \(t\in K^\times\)
multiplies \(D\) by \(t^2\), distinguishing all three points in
the fiber. Thus \((s,D)\) is a complete invariant on this part.

## A quadratic test for the 42 rigid and 10 symmetric lifts

**PROVED with finite-exact inputs.** Set \(\tau=\omega+\bar\omega\)
and let \(N(x)=x^5\) be the norm to \(K\). The ordinary tournament
underlying the phase pair \([x,y]\) has a nontrivial automorphism
if and only if it satisfies one of the two disjoint conditions
\[
 \begin{aligned}
       &N(y)=\tau N(x),\qquad D\in\{0,\tau\},\\
 \text{or}\quad &xy=0,\qquad N(x+y)=\tau .
 \end{aligned}
\]
These are tests on quadratic observables over the binary field,
since conjugation is linear and \(N(x)=x\bar x\).
Here \(D\in\{0,\tau\}\) can equivalently be written
\(\operatorname{Tr}_{K/\mathbf F_2}(D/\tau)=0\).
The order is five at \([0,0]\) and \([\tau,1]\), three at
the other eight successes, and one otherwise.

The first condition includes the origin. Away from zero it says
that the direction has norm \(\tau\). There are five such
directions, of which only \(\tau^2\) is rational since
\(\tau^2+\tau+1=0\). This direction contributes all three
points and the other four directions contribute one each,
at \(D=\tau\). The second condition adds one point on each axis.
This gives \(1+3+4+2=10\), with the following refinement.

| Ordinary automorphisms | Self-converse affine types | Moving affine types |
|---:|---:|---:|
| 1 | 10 | 32 |
| 3 | 4 | 4 |
| 5 | 2 | 0 |

For the finite verification, take each of the 52 shift orbits
and invert the two even words to a normalized tournament.
If the words are \(u,v\), the phase digit at midpoint \(i\)
is \(u_i+2(v_i\mathbin{\oplus}(|u|/2\bmod2))\). Decode the
comparison signs on steps one and two as \((+,+),(-,+),(-,-),(+,-)\)
in order of phase digit. For every board test all 120 permutations
against its ten directed edges. The checker verifies the test
on every orbit, as well as the seven rigid and five symmetric
ordinary classes on forgetting the marking.

In fact \((N(x),N(y),D)\) identifies every type up to converse.
For nonzero \(x=a\omega^i,\ y=b\omega^j\) with \(a,b\in K^\times\)
the first two values determine \(a,b\) by squaring, while
\[
          D=ab(\omega^{j-i}+\omega^{i-j})
\]
distinguishes \(j-i=0,\pm1,\pm2\) up to sign. The sign ambiguity
is precisely converse. If either entry is zero the norms suffice.
There are therefore \(16+36/2=34\) triples. Independently, averaging
\(2^{\#\text{orbits on pairs}}\) over the 120 permutations gives
34 ordinary unlabeled simple graphs on five names. The equal
counts alone supply no map to those graphs.

## Six markings and the two lists

The action of \(G={\rm SL}_2(K)\) on columns \((x,y)^\top\)
commutes with common scalar multiplication and preserves \(D\).
On the five names \(V=\mathbf P^1(K)\) it induces \(A_5\). Indeed
there are \(15\cdot4=60\) matrices, and the action is faithful
since only scalar matrices fix all lines, and only the identity
among those has determinant one. The only index-two subgroup of
\(S_5\) is \(A_5\), since transpositions generate and are conjugate.

For a nonrational slope \(s\), a matrix over \(K\) fixing its line
also fixes the line of \(\bar s\). In the basis of these two
conjugate vectors its eigenvalues are \(u,\bar u\), where
\(u\bar u=1\). Conversely every such choice gives a matrix over
\(K\) since the field conjugation interchanges the basis vectors
and interchanges the eigenvalues. Hence the stabilizer is cyclic
of order five. Each nonidentity element has exactly these two
fixed lines. The six conjugate pairs therefore give six distinct
order-five subgroups of \(A_5\). They exhaust them, since the
24 five-cycles come four per subgroup. The subgroup specifies
a cyclic order up to affine change, exactly a marking. The three
nonzero \(D\)'s give three transitive \(G\)-orbits of size twelve.

Fix one marking \(m=\{s,\bar s\}\) and let \(H\) be its order-five
subgroup. The \(H\)-orbits on nonrational directions have sizes
\(1,1,5,5\). Each five-orbit projects bijectively to the five
other markings, equivalently the five outgoing edges at \(m\) in
the complete graph on markings. Indeed conjugation commutes with
\(H\) and cannot act without a fixed point on a set of odd size.
It exchanges the two five-orbits.

Choose one five-orbit to join the two fixed directions. This gives
the **seven and five** lists, with an explicit identification of the
short list with the open portion of the long one by conjugation.
It takes one binary choice. For example choose \(s\) rather than
\(\bar s\) and divide the ten remaining directions according to
\[
             \left(\frac{v-s}{v-\bar s}\right)^5
                  \in K^\times\setminus\{1\}.
\]
The quotient inside the power sends \(s,\bar s\) to zero and
infinity. It sends the five rational directions to the norm-one
elements, and \(H\) acts by multiplication by \(\mu_5\). Thus the
two values distinguish exactly the two orbits. An element of \(G\)
interchanging \(s,\bar s\) acts on this coordinate by \(z\mapsto c/z\)
with \(c^5=1\), since it preserves the rational set. Such an element
exists by transitivity. It exchanges the two orbits. Consequently the
order-ten setwise stabilizer of the marking does not specify which
orbit to join to the fixed pair.

To identify the fixed directions with the two closed pentagons of
the [regular tournament model](tournament-five-chan-pak-odd-cycles.md),
choose a generator of \(H\) and assign one fixed direction to its
pentagon and the other to its square's pentagon. This requires a
convention. In particular the element interchanging the fixed
directions inverts a generator and preserves each undirected
pentagon. The two actions differ. Likewise the phase operation
\(S\) acts on directions by \(v\mapsto1/v^8\). On \(V\) this
interchanges zero and infinity and fixes the three nonzero names.
It moves the marking, since no transposition normalizes a five-cycle
subgroup. This operation and the four-cycle on the original sites
have distinct permutation types.

## The first digit of the ternary ladder

On the twelve nonrational directions, the three determinant values
give exactly the first digit of the
[ternary construction](tournament-five-gaussian-ternary-ladder.md).
Use \(K^\times\) as the cyclic group of starts on a directed
triangle, marking 1 and choosing one of its two generators to
orient it. The marked reflection is \(D\mapsto D^{-1}\).
The formula for \(S\) gives \(D(S[x,y])=D^8=D^{-1}\).
Thus after the choice at \(m\), rank four gives \(21+15\).
Appending further independent copies of \(K^\times\) gives
\(7\cdot3^j+5\cdot3^j\), with conjugation on the base directions
identifying the two open parts and simultaneous inversion realizing
the digit reflection. For a chosen fixed marking, the full operation
\(S\) need not preserve the two lists. The decomposition counts
the indexed lists, independently of ordinary Hamiltonian-path
attainability.

## Reproduction

**FINITE-EXACT.** The [checker](../04-computation/experiments/tournament_five_alternating_module.py)
uses the entire 256-pair word space, the 60 projective transformations
and all 120 site permutations. It tests ranks, the quadratic symmetry test, phase operations,
the two matrix interpretations and both choices at every marking.

    python3 -B 04-computation/experiments/tournament_five_alternating_module.py
    python3 -OB 04-computation/experiments/tournament_five_alternating_module.py
