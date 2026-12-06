# 13, 14, 23, 24: two squares, two projective lines, and a Golay trio

Companion to [Neményi and the pentagon](NEMENYI-COHERENCE.md). The two-digit edge names are not field coordinates. The bridges below distinguish the roles and then give a concrete shared group action.

## Four edge names: two incompatible squares in the same tetrahedron

The stress repair uses the cut \(C=\{13,14,23,24\}\), the square with cyclic order \(1,3,2,4\). Its missing matching is \(M=\{12,34\}\). In contrast the native pentagon transport \(\rho=(1\,2\,4\,3)\) has rim \(R=\{12,24,34,13\}\), missing matching \(B=\{14,23\}\). The third matching \(A=\{13,24\}\) is the common pair of sides of these squares. The action of \(\rho\) exchanges \(M,A\) and preserves \(B\), with \(\rho^2=(14)(23)\). In particular the pentagon clock is not a quarter-turn of the stress square.

This is the tetrahedral matching action \(S_4\longrightarrow S_3\) from the [earlier Fibonacci-box and K4 work](../../../07-reflections/fibonacci-boxes-farey-and-the-k4-matching-triple-opus-20260728.md). The kernel is the Klein four group: each double transposition fixes the three matchings and the induced action is onto. Each matching stabilizer is its square's dihedral group of order eight (preimage of a point stabilizer); the two stabilizers have intersection exactly the Klein four group and together generate \(S_4\). So only \(\rho^0,\rho^2\) preserve the stress square, and only \(\rho^0\) among the four phases preserves the particular repair edge 23. In all four phases the pair \(B\) remains intact. A matching or unsigned square is therefore a strictly weaker continuation mark than a chosen edge with its phase.

Fixed-net signs give the separate group \(\mathbb F_2^4/\langle(1,1,1,1)\rangle\) of 8 cuts, on which \(S_4\) acts by permuting vertices. These are operations on the labelled comparator, not automorphisms of its particular oriented tournament. Likewise the \(S_4\) just used is a label action, not the symmetry group of a strong four-tournament.

## The integers: 13→14 and 23→24 are the same construction with different parity

For any odd prime \(p\), identify \(\mathbb P^1(\mathbb F_p)\) with the one-dimensional subspaces of \(K=\mathbb F_{p^2}\) over \(\mathbb F_p\). Multiplication by \(K^\times/\mathbb F_p^\times\) gives a cyclic group of order \(p+1\) acting regularly (one element takes any given point to any other). Its image inside \(\mathrm{PSL}_2(p)\) is the subgroup \(T\) of order \((p+1)/2\): multiplication by \(b\) has determinant \(N(b)\), so the projective determinant-square test selects half.

Frobenius \(x\mapsto x^p\) normalizes the projective torus and inverts it. Multiplying Frobenius by a suitable \(b\) puts it in \(\mathrm{PSL}_2(p)\), and its projective square is identity since \(b b^p\) is scalar. Together with \(T\) it generates the dihedral group \(N\) of order \(p+1\), the nonsplit torus normalizer. To see the normalizer has no more elements, diagonalize a nontrivial torus element over \(K\); any normalizer preserves its pair of conjugate eigendirections and is either multiplication by \(b\) or multiplication followed by Frobenius. This argument here is for \(p\ge5\).

The involutions outside \(T\) have determinant-square trace-zero representatives and characteristic discriminant \(-4\det\). Thus they have two fixed projective points if \(p\equiv1\bmod4\), none if \(p\equiv3\bmod4\). Any nonidentity element of \(T\) acts freely. It follows that \(N\) acts regularly when \(p\equiv3\bmod4\), but when \(p\equiv1\bmod4\) it preserves the two \(T\)-orbits, since an outside involution fixes a point and hence cannot exchange the orbits.

| Prime | Projective sites | Torus in PSL | Dihedral action |
|---|---:|---:|---|
| 13 | 14 | \(C_7\) | Two heptagons; each reflection fixes two sites in total |
| 23 | 24 | \(C_{12}\) | One regular 24-site action; no nonidentity element fixes a site |

The full Singer cycle is \(C_{14}\) or \(C_{24}\) in PGL, not in PSL. On the 13 side, the order-14 group normalizes a Sylow 7-subgroup; compare the Fano multiplicative group \(C_7\) inside \(C_7{:}C_3\), where field Frobenius squares the labels instead of inverting them. They use the same seven positions, not the same action. The order-four slot transport cannot embed in the order-14 group, while the order-24 group contains it in \(T\). In fact \(\mathrm{PSL}_2(13)\) has no order-four element: its projective semisimple orders divide 6 or 7, and its nontrivial unipotents have order 13.

## Six pentagon clocks make three Golay octads

On the 23 side, use the [prior projective Golay model](../pollock_5988_rotating_centers_20261203/LEECH.md). Its code is the binary span of the translates of the nonzero quadratic residues in \(\mathbb F_{23}\) with the marked infinity coordinate added to each row. The [Atlas](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M24/) records \(\mathrm{PSL}_2(23)\) and the point stabilizer \(M_{23}\) as different subgroups of \(M_{24}\). In this model an explicit generator of the torus's order-four subgroup has six cycles (23 in the replay denotes infinity):

    (0 15 ∞ 8) (1 4 5 7) (2 9 14 21)
    (3 11 17 13) (6 12 20 10) (16 18 19 22).

Each cycle can carry the native four slot labels in order \(1,2,4,3\). This is an embedding of the clock, not of a tournament on all 24 sites. The exact [code replay](torus-golay-replay.js) constructs all 4096 words, checks the normalizer preserves the code, and finds that the clock fixes exactly eight words: weights \(0,8,16,24\) with multiplicities \(1,3,3,1\). Its three invariant octads are unions of cycles \((1,6),(2,4),(3,5)\), indexing the displayed list from 1. The other fixed words are their binary sums. This is **not** a Golay sextet of tetrads, which would require all fifteen pairs to give octads.

Because the dihedral group \(N\) acts regularly on 24 sites and normalizes the clock, it permutes the three invariant octads transitively. An octad stabilizer has order eight, contains the clock, and projects to a reflection subgroup of \(N/C_4\simeq S_3\); it is therefore dihedral of order eight. It acts regularly on that octad. Choosing a reflection subgroup of order two and passing to its four cosets gives the ordinary square action, with the native \(C_4\) acting as a four-cycle. This is the precise return from Golay coordinates to the four-slot surface. The two distinct square stabilizers above specify *which* marking is being matched.

There is a sharp boundary: the PGL Singer 24-cycle is an odd permutation so cannot belong to the simple group \(M_{24}\) in this action. The regular group that survives the Golay condition is dihedral, not cyclic. The distinction between a set of 24 labels and the operators allowed to move them recurs here exactly as it did for the pentagon.

## Other inherited roles and their guards

- The [13/24 ledger](../marked_24_13_descent_wheel_20261116/ARCHIVE.md) uses the opposite sign \(13-1=12\): 2 has order 12 mod 13, \(A_{12}^{2}\) has rank 24 and Coxeter number 13, and 13 divides the denominator of \(B_{24}\). These are the wheel, a root system and a denominator, not the nonsplit \(13+1\) action. The distinction between the \(p-1\) and \(p+1\) sides is structural: field scalars versus quadratic extension modulo scalars. The rank/Coxeter entry is also tabulated in [Chenevier's Niemeier work](https://gaetan.chenevier.perso.math.cnrs.fr/niemeier/niemeier.html).
- Both 13 and 23 are Ogg primes, hence occur in the Monster order; see [Aricheta](https://doi.org/10.3842/SIGMA.2019.007). That common membership does not force the same projective transport. On the 23 side the full 24-coordinate code and point-stabilizer picture \(M_{24}\supset M_{23}\) are different from a 23-point translation orbit with one distinguished fixed point.
- The [physical Golay tournament bank](../chanpak_h23_golay_chains_20261124/DODECAD-CHAIN.md) already supplies 24 genuine marked switches. A projective or Mathieu coordinate action need not preserve the Hamiltonian count of that bank: the count also reads the ordered split between its two chains. The replay sharpens this limit: the quarter-turn fixes **no** dodecad but takes exactly eight dodecads to their complements (four unordered splits; for example mask 0xa93e23, with infinity bit 23). The half-turn fixes 32 dodecads. For a complemented split use \(a,b\) for the two contact weights, \(x=k-a,\ y=k-b\) and \(w=a+b\) as in the old bank. One quarter-turn swaps \(a,b\) and hence changes the old reading by \(H_{\rm before}-H_{\rm after}=2\cdot3^w(2^x-2^y)\); the symmetric term is unchanged. A corresponding exchange of which chain occupies which reader role cancels this difference exactly for the Hamiltonian total by the old gluing law. Without changing reader, the half-turn already preserves the ordered weights and the count. Neither operation is asserted to return every marked endpoint or to place an arbitrary prescribed target.
