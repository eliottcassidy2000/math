# Halves, evens, odds: exact midpoint depth under Pythagorean rotations

The [half-trace archive](../05-knowledge/results/half_trace_moore_full_dyadic_envelopes_20261209/README.md) distinguishes the integer and strict-half rails of ½Z and keeps their joint parity in the fold. The [rational unit-step archive](pythagorean-ternary-tree-rational-unit-components-and-moore-veto.md) keeps the odd hypotenuse denominators of the ternary Pythagorean tree. Here both registers are needed, for an exact midpoint question. This is a coordinate theorem, not a Moore-57 existence statement or a dyadic address construction for its Gram kernel.

Write G=Z[i] and G_d=2^(−d)G. For u,v of equal Euclidean length the midpoint m=(u+v)/2 and half-chord h=(u−v)/2 satisfy
    Re(m·conj(h))=0,   |m|²+|h|²=|u|²=|v|².
This gives literal orthogonal legs. The even and odd address rails are a parity register for the change of coordinates, not orthogonal subspaces.

## Odd admissibility and the one-bit midpoint question are separate

Let ρ be a rational complex unit. It can be written
    ρ=ε g/conj(g),    g=a+ib,    gcd(a,b)=1,    a,b of opposite parity,
where ε∈{1,−1,i,−i}. To see this, rotate by a Gaussian unit so that in the primitive integer triple for the real and imaginary numerators the real leg is odd. The two halves of the hypotenuse plus and minus that real leg are coprime squares, giving the usual (a²−b²,2ab,a²+b²) parametrization with signs. The axis cases come from Gaussian units. Since gcd(a,b)=1 and a,b have opposite parity, g and conj(g) are coprime in G: a common Gaussian prime would divide both 2a and 2b and hence lie over 2, but 1+i divides neither.

Consequently the complete set of u∈G_d for which v=ρu stays in G_d is
    u=conj(g) z,   v=ε g z,    z∈G_d .
The admissible u form an index a²+b² sublattice of G_d. That index is odd. Multiplication by g or conj(g) is invertible on numerator residues modulo every 2^j. It preserves the minimal nonnegative dyadic depth of z, so both endpoints have the same exact depth.

**No leg swap at parity (ε=±1).** Midpoint and half-chord are a z and −ib z in one order (up to sign). Both remain on the endpoint depth lattice. For exact endpoint depth d≥1, the leg with odd scalar remains exactly at depth d; the even scalar improves the depth by its 2-adic valuation, clipped at zero. A zero leg has depth zero.

**Leg swap at parity (ε=±i).** For ε=i the legs are
    m=(a−b)(1+i)z/2,    h=(a+b)(1−i)z/2,
and ε=−i just exchanges them. Both scalar factors a±b are odd. Writing 2^d z=x+iy, each leg stays in G_d exactly when x,y have the same parity, by the old joint fold rule. For d≥1, exact endpoint depth excludes 00. On phase 11 both resulting numerators stay primitive (one of x+y and x−y is 2 mod 4), so both legs have exact depth d. On 01 and 10 both legs have exact depth d+1. Thus among the three exact-depth parity phases two pay an extra level and one does not. This is a statement about residues, not a probability assumption on inputs.

The two charts can have exactly the same odd obstruction and different half bills. For g=2+i, u=2−i gives v=2+i with an integer midpoint; multiplying that v by i gives v=−1+2i with midpoint (1+i)/2. Both came from the same index-five admissible lattice. Rescaling the latter pair by 1+i puts the midpoint back on the integer grid. The question is not answered by remembering the hypotenuse 5 but forgetting which leg was even.

## What actually transfers to the comparison paper

For a nonzero primitive integer affine relation r of positive mass S (sum of positive entries; sum of all entries zero), a dyadic address at denominator H=2^d uses nonnegative integer shares summing to H. If two such addresses have difference proportional to r and their **formal midpoint is also an address at H**, their numerator difference is kr with k a nonzero integer (primitivity), and every entry is even (same endpoint parity). Hence k is even and H≥2S. Conversely if H≥2S, endpoints 2r⁺ and 2r⁻ with identical padding of H−2S have integer midpoint at H, so this cost is exact at the level of addresses. Positivity or Participation in a particular diagram is a separate constraint.

For the same relation, a common-displacement comparison can use endpoint difference r at H≥S+1, using at least one spare share; it does not demand the even relative numerator. This is why the projective fold is a real depth obstruction only for the midpoint recipe. Compare [Euler's common-displacement construction](https://github.com/eliottcassidy2000/math/blob/2053f931a65c4de90715824129453cb34ddc83cc/research/euler-moore-cyclic-optimal-ties-shallow.md) and [Weil's Moore midpoint obstruction](https://github.com/eliottcassidy2000/math/blob/66b9fb505b4b2cf1e0c76bbe8de70f95b1e55fa8/research/weil-moore-midpoint-depth-seven-girth-obstruction.md). Their exact ties require more than an orthogonal-pair identity.
