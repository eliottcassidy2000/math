# Which metagraph faces leave an odd Gilbreath apex?

**PROVED.** Fix the Hamilton path $0\to1\to\cdots\to n-1$, $n\ge4$.
Its tiles are the nonconsecutive pairs. A bit one means a reversed arc.
Work in the labelled cube covering the flip metagraph, so that repeated
visits to an isomorphism class retain their order and multiplicity.
The [potential law, THM-5271](../01-canon/theorems/THM-5271-the-count-is-a-potential-on-the-flip-metagraph-the-seam-ladder-implies-chan-pak-the-microcosm-3-1-6-1-21-the-square-sum-cycle-at-32-and-the-order-10-near-join-reach.md)
records the change of Hamilton count $H$ on one edge. Here we integrate
over faces and keep the full ordered slot polynomial $P(z)$, counting
$z$ path slots with empties allowed.

## Exact top differences

Free $d=2\lfloor(n-1)/2\rfloor$ tiles $S$. Freeze all others arbitrarily.
Then
$$
 \sum_{x\in\{0,1\}^S}(-1)^{|x|} P_x(z)=C_S z^{n-d}.
$$

| Undirected graph on the free tiles | $\lvert C_S\rvert$ |
|---|---:|
| One path of length $d$, ignoring isolated vertices | 2 |
| Two nontrivial paths of even lengths, necessarily spanning | 4 |
| All other cases | 0 |

Indeed sum over orders in the slots. Cancellation is complete unless
every free arc is used within a slot. Those arcs must form a linear
forest. Each path component is consecutive and uncut. When $n$ is odd
there is one spanning path with two traversals of equal sign. For even
$n$ there are two components including isolates. In distinct slots their
orientations are independent. In a shared slot, pair each concatenation
with its reversal. Exactly one satisfies the intervening frozen arc and
both have the same sign. The sum thus counts just one component order,
with the orientation signs factored. A positive length $l$ contributes
up to sign $1+(-1)^l$ and an isolate contributes one. Both slot cases
have the same factor. This also proves the degree cap. Above $d$ the
only possibility is an odd-length spanning path with opposite signs.
For odd $n$ use the path of even labels followed by odd labels, each in
increasing order. For even $n\ge6$ use this on the first $n-1$ labels.
At four use $2,0,3$.

This is the top-face form of the forced-path mechanism in
[THM-4757, linear forests](../01-canon/theorems/THM-4757-linear-forest-loop-expansion-of-hamiltonian-paths.md).
For $n=5$ the path $0,2,4,1,3$ has no spine edge between its endpoints.
Its nonzero coefficient corrects the exclusive origin asserted in
[THM-288](../01-canon/theorems/THM-288-max-degree-from-hamiltonian-cycles.md)
and the inference from leading cancellation to all lower degrees in
[THM-289](../01-canon/theorems/THM-289-generalized-reversal-cancellation.md).
The all-chord cycle can contribute one degree below its leading term.

## From signs to absolute differences

Read the $2^d$ heights in a Gray path on the face. Its alternating signs
agree with the cube signs up to a common factor. Apply successive
absolute differences to $a_i=(H_i-1)/2$. Modulo two this is adjacent
XOR, the sheared nearest-neighbor Rule 90 on one checkerboard. Row
$2^d-1$ of Pascal's triangle is all ones modulo two, since
$(1+x)^{2^d}=1+x^{2^d}$ over the binary field. The apex is therefore
$C_S/2\bmod2$. Equivalently the original $H$ apex is $2\bmod4$ exactly
on the one-path faces. The parity conclusion even allows arbitrary
reordering, although the integer alternating sum needs the signs.

Inside **any fixed homogeneous enclosure** the same parity law holds.
A host count is linear in the ordered nonempty path-cover counts of
the varying block, by cutting at its maximal visits. Those counts are
the binomial coefficients of $P$ in the basis $\binom zj$. The signed
sum therefore replaces the block by a transitive block on $n-d$ vertices
and multiplies by $C_S$. The substituted host has odd height. This
explains how the signed change survives arbitrary exterior structure.
The calculation concerns the difference operator used on primes in
Gilbreath's problem. It assumes no equality between prime gaps and the
sequence of metagraph heights.

## A 75 percent family with growing gaps

Use six vertices. Reverse just $03,05$ among the fixed chords. Toggle
$02,24,14,15$ in that bit order from low to high by $i\oplus(i\gg1)$.
Every board is strong via $05$. The heights are
$$
 19,15,29,29,37,33,25,37,43,33,43,43,43,43,25,33 .
$$
Their signed sum is $-2$ and their actual absolute-difference apex is 2.
There is no pair separated by two, even away from edges.

Wrap each board $B$ cyclically as $B\to x\to C\to B$ with $x$ a singleton
and $C$ transitive on $s\ge1$ vertices. This is still a face of strong
boards with the same flips and a common spanning path. Write
$h=P_B(1),k=P_B(2)$. By the [cyclic formula](chan-pak-independent-questions.md#4-reverse-construction-inside-a-prescribed-block-class)
the height is $(k-h)2^s-(k-3h)$. The ordered list of distinct coefficient
pairs is
$$
 (201,171),(237,199),(279,229),(291,233),
 (327,261),(339,265),(381,295).
$$
Comparing the six adjacent gaps gives the exact minimum
$12\cdot2^s-4$. For every $s$ the apex stays $2\bmod4$ and **exactly
12 of the 16 corners have $G=1$**, allowing all odd residues in future
enclosures. This fraction counts marked corners.

Here is a finite certificate for the infinite $G$ assertion. The four
corners at 15 or 33 already have $3\mid G(B)$, which persists.
Set $P_i=P_B(i)$, $C_i=i^s$, $D_i=P_{i+1}-P_i$ and
$A_i=P_{i+1}+P_{i-1}-3P_i$. If an odd prime $q$ divides the new $G$,
the wrapped polynomial vanishes identically as a function modulo $q$.
Interchanging $B,C$ in the cyclic calculation gives, for $1\le i<q$,
$$
 D_i C_{i+1}=A_i C_i+D_{i-1} C_{i-1}\pmod q.
$$
For $q\ge7$ put $F_0=0,F_1=1,L_1=1$ and iterate through $i=5$,
$$
 F_{i+1}=A_iF_i+D_{i-1}^2F_{i-1},\qquad L_{i+1}=D_iL_i .
$$
Then $F_i=L_i C_i\bmod q$ without dividing by any differences.
Since $C_{2r}=C_2 C_r$, $q$ divides both integers
$$
 R_r=L_2 F_{2r}-F_2 F_r\prod_{j=r}^{2r-1}D_j,\qquad r=2,3 .
$$
For the remaining heights $19,29,37,25,43$ respectively, the gcds
are $7,7,1,1,1$. At $q=3,5,7$ testing $1\le s\le q-1$ in the original
recurrence eliminates every case, with $C_0=0$ throughout.

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_rule90_spine_faces.py)
tests all top faces on orders four through six at slots 1, 2, 3, derives
the six-vertex polynomials from both vertex orders and subset counts,
and directly checks enclosures of lengths 1 and 2.

    python3 -B 04-computation/experiments/chan_pak_rule90_spine_faces.py

**OPEN.** A signed two-unit contrast can require many summands. Even an
actual folded apex of two and a majority of universally admissible corners
need not give a two-unit edit between two tournaments.
