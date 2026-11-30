# Recovering odd-modulus multiplication from the directed Collatz rows

**PROVED.** Fix an odd modulus \(q\ge3\). On its residues draw the two arrows from each \(x\) to
\[
 f_{k,\epsilon}(x)=2^{-k}(3x+\epsilon),\qquad \epsilon=\pm1 .
\]
In \(G_{q,k}\) keep the directions and erase the two sign labels. When several values of \(k\) are present, keep their layers distinguished. This specifies the observations. A *frame* identifies the vertices with the standard residues by a graph isomorphism. Counts of compatible operations below refer to operations obtained by transporting the standard ones in such a frame. Every single signed arrow has a positive odd integer lift with exact valuation \(k\), by imposing \(3x+\epsilon\equiv2^k\pmod {2^{k+1}}\) in addition to its source residue modulo \(q\). Each layer combines integer lifts with different valuations in the other layers. Its residue walks alone give no integer convergence or periodicity claim.

The [previous one-eighth result](../ramanujan_collatz_eighth_wedge_20261130/README.md) goes from an indexed table to the signed affine rows. Here we reverse the information flow. For \(3\nmid q\), even one layer with \(k=1\) determines the whole table up to the two choices of sign. For every odd \(q\), two consecutive layers recover every distinction in the entire signed-choice system with the signs erased. The first modulus where one layer at \(k=1\) leaves a choice of how to add the others is **27**.

## One layer recovers an additive cycle

For odd \(n\ge3\) first consider a general pair of affine maps \(x\mapsto ax\pm b\) with \(a,b\) units. From its directed graph join the two targets of each source by an undirected edge. The resulting graph is the full cycle of step \(2b\), because the centers \(ax\) traverse all residues. Every automorphism of that cycle has the form \(x\mapsto sx+c\), \(s\in\{1,-1\}\). The midpoint of the target pair forces \((a-1)c=0\), and each such affine map does preserve the graph. Global negation exchanges the two signs. If an individual branch label is retained as part of the structure, the sign \(s\) must be positive. The same argument compares two pairs with steps \(b,b'\): an isomorphism has linear coefficient \(\pm b'/b\), and comparing the target midpoints forces the same slope \(a\).

For \(3\nmid q\) and fixed \(k\), this gives exactly \(2\gcd(q,2^k-3)\) possible frames. To recover coordinates one may choose an orientation on the cycle and an allowed origin. With \(k=1\) only the additive origin solves the midpoint condition. The two cycle orientations give the multiplications \(xy\) and \(-xy\) on the same named vertices. Both the addition and the two opposite choices of multiplicative identity can be read this way.

## Equal outgoing rows and the factor of three

Let \(q=3n\), with \(n>1\) odd. Two vertices have the same two successors exactly when they agree modulo \(n\), since the midpoint of the pair is \(3x/2^k\). Collapsing these triples gives \(G_{n,k}\). Each actual target upstairs has either no incoming arrows or receives them from every member of exactly one source triple. Indeed \(2^ky\pmod3\) uniquely determines the admissible sign when \(3\nmid y\), and neither sign works otherwise.

Conversely one obtains \(G_{3n,k}\) from \(G_{n,k}\) intrinsically. Over each vertex \(v\) place one vertex for each incoming base arc and another \(3-\deg^-(v)\) vertices with empty incoming rows. For every arc \(u\to v\) join **every** member of the fiber over \(u\) to the copy for that arc over \(v\). Different outgoing arcs have different target fibers since \(n>1\). Thus the possible permutations inducing the identity downstairs form \(\prod_v S_{3-\deg^-(v)}\). Every base automorphism lifts, by transporting arc copies and carrying a chosen numbering of the unused copies. Therefore the extension splits. At \(q=3\) every vertex points to the same two nonzero vertices, giving two permutations directly.

Write \(q=3^e m\) with \(3\nmid m\). Within \(G_{n,k}\), for \(3\nmid n\) all indegrees are two, whereas for \(3\mid n\) they are zero at the \(n/3\) multiples of three and three elsewhere. Iterating the reconstruction now gives
\[
 |\operatorname{Aut}(G_{q,k})|=2\gcd(q,2^k-3)\,6^{A(q)},\qquad
 A(q)=
 \begin{cases}0&e=0,\\m(3^{e-1}-1)/2&e\ge1.\end{cases}
\]
Also \(G_{q,k}\cong G_{q,l}\) exactly when \(2^k\equiv2^l\pmod m\), with the condition vacuous at \(m=1\). Necessity follows by repeated quotient and the unit-slope argument. Sufficiency follows by rebuilding intrinsic triples. In particular there are exactly \(\operatorname{ord}_m(2)\) isomorphism types over all positive valuations, counting one if \(m=1\).

Both \(7\) and \(21\) have exactly three such types and only two frames in each, because \(3\notin\langle 2\rangle\pmod7\). The modulus 21 is the canonical triple lift of 7. The same lift pairs 5 and 15, where \(k\equiv3\pmod4\) instead gives ten frames. These are exact relations between residue graphs; the [tournament exclusion at 7 and 21, THM-1370](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) concerns a different predicate.

## Two valuations recover a translation of Jacobsthal length

At \(q=3n\), compare the successor rows of a source fiber \(x\) at layer \(k\) and a source fiber \(z\) at layer \(k+t\), with \(t\ge1\). They intersect exactly when
\[
          z=2^t x\pm J_t\pmod n,\qquad
          J_t=\frac{2^t-(-1)^t}{3}.
\]
Indeed a common target requires \(2^t(3x+\epsilon)=3z+\eta\pmod {3n}\). Reduction modulo three forces \(\eta=(-1)^t\epsilon\). Division by three gives the formula and its converse. For \(t=1\) the same two affine predecessors underlie the [signed integer bridge](../chanpak_collatz_norm_clock_20261115/TABLES.md).

Take the common-target relation as a new pair of maps on source fibers. The two targets of every pair differ by \(2J_t\), and their centers cover the whole base since \(2^t\) is a unit. Joining targets yields exactly \(\gcd(n,J_t)\) additive cycles of length \(n/\gcd(n,J_t)\); when the two targets coincide we count the singleton component. Thus a number from the earlier [three-colour Chan–Pak seam](../chanpak_hadwiger_planar_folds_20261122/UNIT-PORTS.md) measures how much of the additive coordinate is visible. On a length-\(t\) path with two different prescribed end colours, the number of proper three-colourings is \(J_t\): the adjacency matrix \(\mathbf 1\mathbf 1^t-I\) on colours has eigenvalues 2 and \(-1\), giving that off-diagonal entry in the \(t\)-th power. Here that very same integer is a signed translation offset. At gaps \(3,4,5,6\) the offsets are \(3,5,11,21\). A common factor with \(n\) splits the visible additive cycle precisely as above.

At \(t=1\) the induced pair is \(z=2x\pm1\) on *every* odd base. The one-cycle proof forces any common automorphism on the quotient to be identity or negation, since its translation must satisfy \((2-1)c=0\). Marking the individual signs excludes negation. For \(3\nmid q\) apply the one-cycle argument directly to both layers: any common translation satisfies \((2^k-3)c=(2^{k+1}-3)c=0\), hence \(c=0\). The case \(q=3\) is immediate. If the quotient action is identity, every vertex with an incoming arc upstairs is fixed: its source fiber and its target fiber specify it. All the remaining freedoms are permutations of the triples over indegree-zero base vertices. Each such permutation preserves every layer, even with its signs marked, since the three vertices have identical outgoing rows of each sign and never occur as targets. Negation also preserves all layers if signs remain erased.

Consequently for **any consecutive pair of positive valuations**, the group preserving both layers already preserves all positive valuations. Its order with signs erased is
\[
           2\cdot 6^{B(q)},\qquad B(q)=
           \begin{cases}q/9&9\mid q,\\0&9\nmid q.\end{cases}
\]
Marking the signs divides this order by two. The group consists of the displayed independent permutations and global negation. Starting just from a given \(k=1\) graph on named vertices, the number of distinct compatible enrichments by all remaining unlabelled-sign layers is the index \(6^{A(q)-B(q)}\). Thus the full collection is uniquely determined when \(27\nmid q\). At \(q=27\) the index is six, and the second valuation distinguishes all six choices.

## Coordinates versus actual multiplication tables

Equip the observations with the entire collection of sign-erased layers, or equivalently any consecutive pair for purposes of identifying its possible frames. The number of **different multiplication tables** compatible under relabelling is
\[
   \frac{2\cdot6^{B(q)}}{\nu_e},\qquad
   \nu_0=\nu_1=1,\quad \nu_2=2,\quad \nu_e=3\quad(e\ge3).
\]
The number of frames is the numerator. To obtain the quotient one must identify frames yielding the same multiplication law.

Indeed every multiplication-preserving permutation fixes the multiplicative identity. At \(9\nmid q\) this excludes negation and settles the claim. At \(9\mid q\), such a permutation belongs to the group acting inside the empty-incoming triples, since negation, even followed by one of those permutations, moves 1. Using coordinates \(\mathbb Z/3^e\times\mathbb Z/m\), it fixes every pair whose first coordinate is a unit. Those pairs together with \((3,1)\) generate the entire multiplicative monoid. Its image of \((3,1)\) must be \((3+s3^{e-1},1)\) for \(s=0,1,2\). At \(e=2\) one choice is the idempotent \((0,1)\), impossible for the image of a nonidempotent. All other choices are attained. Write \(u=1+s3^{e-2}\), a unit for the retained choices. On a first coordinate of exact valuation \(j<e\) multiply by \(u^j\), leaving a zero first coordinate and the second component fixed. This map is bijective, and products respect it by addition of valuations until the first coordinate vanishes. For \(j\ge2\) the coordinate is unchanged, and at \(j=1\) it stays in its prescribed triple. This establishes the stabilizer and the table count. For example, with valuations 1 and 2, modulus 9 admits 12 frames but only six multiplication tables; modulus 27 admits 432 frames and 144 tables.

## The blue reflection fixes the center label

On the multiplication wedge the first blue board's positional reversal is \((a,b)\mapsto(2^{-1}-b,2^{-1}-a)\). On a coordinate it induces \(J(x)=2^{-1}-x\) with unique center \(4^{-1}\), exactly the diagonal value of the four middle multiplication entries in [THM-4792, merged centre and alternation](../../../01-canon/theorems/THM-4792-two-sheets-mod-odd-m-merged-centre-reflections-unit-shift-and-alternation-classification.md). Computing the two compositions gives
\[
 J f_{k,\epsilon}=f_{k,\eta}J
 \quad\Longleftrightarrow\quad 2^k-3\equiv2(\epsilon+\eta)\pmod q.
\]
Thus the blue mirror exchanges both branches exactly at \(2^k\equiv3\), preserves the positive branch at \(2^k\equiv7\), and preserves the negative branch at \(2^k\equiv-1\). Each condition is modulo \(q\). At 11 the corresponding exponent classes are 8, 7 and 5 modulo 10. At 7 and 21 none occurs. The unique blue incidence in the tournament metagraph exists at all the corresponding tournament orders. Its geometric reflection therefore imposes a test on any proposed directed arithmetic labelling.

Reproduce the finite controls with the following command. The script uses pynauty on 11 moduli through 27, preserving the layer colours in a directed incidence representation, then tests every row of the Jacobsthal overlap over odd base moduli 3 to 53 and mirror identities over odd moduli through 99. The proofs above give the all-order statements.

~~~sh
python3 -B TABLE.py
~~~
