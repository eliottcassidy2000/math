# One frieze diamond, two very different certificate problems

This starts from the [odd-table one-eighth wedge](https://github.com/eliottcassidy2000/math/blob/1e1a2a7f50e16ea3ead380b056ce9931c76841e9/05-knowledge/results/eighth_wedge_xor_octonion_schoenfeld_20261206/replay.js), the [role-mark obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/004888787bbf6d2bf35dcc8064ea10184c2c9d66/abstract-concepts/gilbreath-marked-wedge-disjoint-triangles-and-knight-shear.md), and the [marked PH verifier](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/05-knowledge/results/cauchy_polynomial_hierarchy_marked_tournament_verifier_20261212.md). The connection is exact for the following carriers; it is not a noncollapse proof or a reconstruction of a shtuka.

## A product in a diamond has a sharp additive boundary cost

Write \(M(a)=\left(\begin{smallmatrix}a&-1\\1&0\end{smallmatrix}\right)\). The top-left entry of \(M(a)M(b)\) is \(K_2(a,b)=ab-1\), the two-term continuant. In the ordinary positive Conway–Coxeter frieze associated to a triangulated polygon, consecutive quiddities \(a,b\) count triangles incident at the two ends of one boundary edge. The neighboring diamond reads \(K_2(a,b)\). For \(a,b\ge2\) the **least possible polygon size is exactly \(a+b+1\)**.

Indeed exactly one triangle is incident to both ends of the marked edge. The union of their incident triangles has size \(a+b-1\), and an \(n\)-gon has \(n-2\) triangles. For the converse start from the triangle on that edge and attach fans of \(a-1,b-1\) triangles on its other two edges, with fan tips at the respective marked ends. This attains equality. To increase \(n\) while keeping \(a,b\), attach ears on a boundary edge avoiding both ends. For the standard frieze–triangulation correspondence and continuants see [Ovsienko](https://ovsienko.perso.math.cnrs.fr/Publis/OscNew.pdf).

Thus deciding whether \(N-1\) occurs at that marked diamond with both quiddities at least two and polygon size at most \(S+1\) is exactly
\[
\exists\,a,b\ge2:\quad ab=N,\qquad a+b\le S.
\]
In additive coordinates \(s=a+b,\ \delta=b-a\) with \(a\le b\), the product constraint becomes \(s^2-\delta^2=4N\), and the inverse divides \(s\pm\delta\) by two. The binary-encoded size cap is important: the literal polygon can be exponentially larger than the pair certificate. A decision oracle for this cap, queried by binary search up to \(N+1\), returns the minimum sum of a proper factor pair (or no pair), and the quadratic formula recovers the factors from that sum. Recursing factors \(N\). This shows a polynomial-time Turing reduction *from* factoring search to the binary cap problem; it does not infer a polynomial way to optimize the additive cap given just a list of prime factors.

A different question, **does the smaller quiddity have a proper divisor value at most \(B\)** with no polygon size cap, has the usual \(\mathrm{NP}\cap\mathrm{coNP}\) factoring certificates. For \(2\le B<N\), a yes certificate is \(a,b\ge2,\ ab=N,\ a\le B\). A no certificate is a verified complete prime factorization of \(N\), with either \(N\) itself prime or all its prime factors \(>B\). Primality is checked by [AKS](https://annals.math.princeton.edu/2004/160-2/p12). The same shortest-prime certificate is **not** a no certificate for the near-balanced additive cap: for example the minimum sum for \(N=30\) is \(5+6=11\), not the sum of the factor pair containing its smallest prime. Factoring search itself is a function problem; it is this decision formulation that belongs to both classes.

The residue wedge forgets both the integer scale and, without the sign mark, the difference between products \(N\) and \(-N\bmod m\). With \(a+b\le S\), positive canonical representatives, and \(m>2S\), the signed test \(ab\equiv N\bmod m\) is exact whenever \(m>\max(N-4,\lfloor S^2/4\rfloor-N)\): that exceeds every possible nonzero absolute difference \(ab-N\). If only the unsigned orbit product channel \(\pm N\) is retained, the stronger \(m>N+\lfloor S^2/4\rfloor\) also excludes negative-channel aliases. Without the integer bound, local determinant one does not prevent false products; \(a=b=3,\ N=14,\ m=23\) is already a negative-channel alias with canonical representatives.

## A single additive sum of local products carries unbounded alternation

For each fixed \(k\ge1\), the following is \(\Sigma_k^P\)-complete: quantify Boolean variables in \(k\) marked alternating blocks starting with \(\exists\); the terminal test is one sparse integer quadratic polynomial equal to zero if \(k\) is odd, or unequal to zero if \(k\) is even. Moreover, the polynomial can be presented as an affine integer combination of local two-term continuants. There is no requirement that all the local diamonds live inside one positive polygon.

Take a quantified Boolean circuit with AND and NOT gates. For each AND gate \(z=x\land y\), use
\[
E_{\rm and}=xy-2xz-2yz+3z .
\]
On bits it is nonnegative and zero exactly when the gate is correct. For NOT use \(E_{\rm not}=(x+z-1)^2=1-x-z+2xz\) on bits. Sum the penalties over the circuit. If the innermost block is existential, quantify all gate-value bits in that same block and add \(1-z_{\rm out}\); the sum is zero exactly for a correct accepting computation. If the innermost block is universal, quantify the gate-value bits there and add \(z_{\rm out}\); insist that this sum be nonzero for every gate assignment. Incorrect assignments already have positive cost; the unique correct assignment gives zero precisely on rejection. Thus no extra alternation is needed in either parity. Membership and completeness follow from the usual [quantified-verifier characterization](https://research.ibm.com/publications/the-polynomial-time-hierarchy).

Each Boolean product uses \(xy=K_2(x+2,y+2)-2x-2y-3\), a positive local product diamond with two shared, named inputs. A single odd modulus larger than the total penalty bound and 6 preserves the terminal zero test; the local input coordinates 2 and 3 stay in the positive half if the modulus is at least 7. Every internal gate needs its identity and assignment, but the final check is a single sum. This is genuine Boolean alternation despite locally simple addition/multiplication, unlike the single-factor decision witness. It is not a separation of levels: the proof permits arbitrary quantified shared wiring between the diamonds.

## Deobfuscation boundary

The [independent Lean reading edition, PrimeSelection](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/RationalAbc/PrimeSelection.lean) distinguishes the marked data, bounds, prime avoidance and the abstract vanishing test. Our two finite examples show why preserving a local arithmetic relation is weaker than preserving the **witness domain** and its access rules: the literal versus compressed polygon and the gate values inside a particular quantifier block both matter. A reduction that preserved only an unmarked determinant or a prime-field product would not recover the selector's witness or discharge its universal input hypotheses. No identification with the missing geometric shtuka definition is implied, and this note does not assign a meaning to the ambiguous label MC3.

## If MC3 denotes Max-3-Cut

This interpretation is a separate conditional branch, not an identification of the archive label. For a graph with \(e\) edges use three Boolean color variables \(x_{vi}\) at each vertex. The objective
\[
E=\sum_{uv\in E(G)}\sum_{i=1}^3x_{ui}x_{vi}+(e+1)\sum_v\left(\sum_{i=1}^3x_{vi}-1\right)^2
\]
is the number of monochromatic edges on a legal coloring. On an illegal assignment it exceeds \(e\), because the first sum is nonnegative and some color penalty is at least \(e+1\). Thus a three-cut of size at least \(K\), with \(0\le K\le e\), exists iff \(E\le e-K\). Expand the squares on bits and use the same local diamonds for pair products. The factorization decision compresses a large arithmetic table with an input-dependent modulus; this cut encoding instead uses a fixed tiny product table with input-dependent **wiring**. A single existential choice of all colors is not the alternating problem above.
