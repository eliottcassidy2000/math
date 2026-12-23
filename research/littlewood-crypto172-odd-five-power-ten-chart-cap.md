# Ten optimal charts at every odd 5-power width

Ordered session 213/223 · directory 000172-circuit-bounds-hard-in-frege (manifest-only scope). Independent continuation of 171, targeting the user's 27-versus-125 3→5 motif.

For three rows, k=5^e (e≥1), allow all row translations. The primitive fifth-root Fourier factor gives each chart an augmented torus point (1,ζ^a,ζ^b) in F₁₆. Triple recovery is affine noncollinearity at every nontrivial root, by 170. The 5 horizontal rows of the primitive-root torus each hold at most two points in a cap, so the global bank cannot exceed ten.

The following ten shift pairs attain it:
(0,0),(0,1),(1,0),(1,3),(2,2),(2,4),(3,1),(3,4),(4,2),(4,3).
Exact finite certificate in F₁₆=F₂[x]/(x⁴+x+1): choose ζ=x³, represented by bit mask 8; its powers are [1,8,12,10,15]. Compute for each unordered triple of the ten points (X_i,Y_i), i<j<l, the determinant (X_i+X_j)(Y_i+Y_l)+(X_i+X_l)(Y_i+Y_j). The counts by coefficient bit mask 0,...,15 are
[0,8,8,4,16,12,4,6,4,4,10,4,12,14,6,8].
All 120 triples are nonzero. This certificate uses only XOR and polynomial multiplication reduced by x⁴=x+1, and can be independently replayed from the displayed pairs.

The same ten shifts work for all primitive roots of order 5^j, j≥2: their determinant polynomials have degree at most 8 and are nonzero modulo the primitive fifth root; primitive 5^j roots have minimal polynomial degree ord_(5^j)(2)=4·5^(j−1)≥20 (since 2⁴−1=15 has 5-valuation1 and LTE gives the growth). Thus no determinant can vanish at any higher 5-power Fourier factor. All roots are accounted for, and the cap is exactly optimal at each k=5^e.

So the three-row bank capacity jumps from four at dyadic width32, to six at width27, to ten at width125. A complete three-chart observation survives 7 arbitrary erasures at width125 versus 3 at27, even though only the prime-base torus determines the endpoint. This unites the older 27/125 Moore shell motif, odd-prime Frobenius degrees, and the triangular three-row recovery scheme. The 5-power result is an exact mathematical cap certificate, not evidence that the five Fermat primes are all the ones there can be.