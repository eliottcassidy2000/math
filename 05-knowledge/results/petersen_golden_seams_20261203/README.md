# Five-address transport, recursive pentagon counts and the two Fermat switches

**PROVED.** Replacing vertices by pentagons and edges by affine matchings can carry both golden adjacency eigenvalues through arbitrary depth. The odd integer \(8c(x)-50k+115\), where \(c(x)\) counts pentagons at a vertex of degree \(k\) in a regular graph, adds across the five children at every square-free stage. Divisibility of this integer gives an explicit upper bound on the depth at which the descendants can still have equal counts. At a first stage with quotient squares the total acquires 400 per square. [Tower, proof and figure](TOWER.md)

**FINITE-EXACT.** Two nonisomorphic lifts of the Gewirtz graph realize full affine loop transport on a nonbipartite strongly regular base. They have 280 vertices, degree 12 and girth five. Their horizontal eighth walk traces differ by 70,000, while every odd horizontal trace equals the corresponding quotient trace. The integral first homology of the square complex is cyclic of order four for Gewirtz and of order two for the three comparison graphs. [Constructions, topology and degree-57 restrictions](TRANSPORT.md) · [Seven, eight and nine returns](TRACES.md)

**CONDITIONAL.** For a degree-57 Moore graph with the specified equitable pentagon partition, at each quotient root at least 396 of the 594 exclusive-neighborhood graphs indexed by nonneighbors must be disconnected. Of the 371,250 quotient pentagons through the root, precisely 74,250 must fix each of its five addresses. The partition and the unrestricted degree-57 existence problem remain open. [Local tests](TRANSPORT.md)

**PROVED and FINITE-EXACT.** The known synchronized four-flip targets are 65,537→65,539 and 458,759→458,761. In both original charts two cut queries decode all sixteen states. Adding a global source and sink raises that optimum to three; one cut still certifies either endpoint and reports the number of outstanding flips. The exact five-row gains after adjoining \(s\) downstream vertices are \(1-5s\) and \(1+2s\). A recalibrated 102-vertex board realizes the same septuple target with its three score flips entirely outside the ordinary core. The complete row enumeration excludes this separation for the prime. It also gives a density-zero obstruction to a common-shift-stable strategy with unit index changes. [Proofs, entropy formulas and labels](SEAMS.md)

**PROVED.** For the weighted Fibonacci prime race \(A(X)\), the completed degree-four Hecke function of the golden quintic is positive on the entire real axis, and
\[
\liminf A(X)/\sqrt X<-7/6,\qquad \limsup A(X)/\sqrt X>-5/6 .
\]
The separate prime-square term in the prime-power sum is \(+\sqrt X+o(\sqrt X)\). Either one-sided bound at all exponents \(1/2+\varepsilon\) would imply GRH for this function. These upper and lower cancellation bounds remain open. The explicit excursion theorem concerns the benchmark \(-\sqrt X\). [Proof and exact initial signs](PRIMES.md) · [Independent inherited Hecke construction](../golden_quintic_recursive_colors_20261203/HECKE-BRIDGE.md)

**PROVED locally.** A hypothetical primitive magic square of nine distinct integer squares whose center root has 5-adic valuation one has just three residue symbols, forming a Latin square, through modulus 125. When a fourth symbol first appears, all nine entries become distinct at that very precision. The note gives the precise condition over the 5-adic integers for every center valuation. [Magic-square residue theorem](MAGIC.md)

**PROVED.** At a node of the sum and product parent graph, the golden recursion at node five has minimum intertwining lattice index \(F_{2k}\) and trace \(L_{2k}\). The same indices enumerate certain strong rooted tournament classes, and their Pell identity classifies fivefold hypotenuse pairs on the selected half-integer rail. Preserving both the seven-step negative Collatz itinerary and the −17 residue modulo 65,537 in the specified twin integer family first occurs at level 11,185,152. The independent tournament gate modulo 73 takes the first joint level to 413,850,624. The exact missing rooted profile is identified. [Node arithmetic, the two half-lines and the gate](ARITHMETIC.md)

## Inheritance and limits

The worked Hoffman–Singleton squares prescribe an affine transition on five addresses. The failed two-bank model supplies the degree-57 counterexample to unrestricted repetition of that layout. The marked quadratic defect of the Fermat switches and the fixed address of an odd loop were the underused measurements. The shared operation is composition with a finite permutation; its return count has the same meaning for the horizontal graph and the arithmetic Frobenius element. The quotient loses the offset and the labelled fixed address. Their recovery is responsible for the 20-cycle constraint and the rooted integer defect. The field action can retain an exact residue on both Collatz half-lines without determining the positive integer to be realized as a tournament count. The 3-by-3 Latin residue theorem applies a different predicate, that of being a 5-adic square.

| Reproduction command in this directory | Universe |
|---|---|
| `python3 -B voltage.py` | All squares and integral homology of five named quotient graphs; all vertices of the two certified Gewirtz lifts |
| `python3 -B tower_check.py` | All vertices in the first three lifts of the pentagon |
| `python3 -B traces_check.py` and `python3 -B horizontal_check.py` | All 20 group elements; primitive decorated words through length three; exact 7,8,9 adjacency traces of the two horizontal covers |
| `python3 -B seams_check.py` | All switch settings on the two padded boards and the recalibrated septuple; all positive lower row diagrams and their unit edits at four specified heights |
| `python3 -B magic_check.py` | All single offsets at the specified moduli and all allowable primitive pairs up to modulus 625 for the tested centers |
| `python3 -B arithmetic_check.py` and `python3 -B prime_check.py` | Integral node and Collatz controls, Fermat periods, exact prime-race signs through 1,000 and rational Mellin estimates |
