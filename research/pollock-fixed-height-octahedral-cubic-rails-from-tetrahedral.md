# Fixed-index two-rail coverage transfers exactly to octahedra and cubes

Write F(x)=(x³−x)/6 for shifted tetrahedra, O(x)=(2x³+x)/3 for octahedra, and C(x)=x³ for cubes. For any list of positive integer indices with sum s and shifted tetrahedral sum J, there are exact identities
```
ΣO = 4J+s,     ΣC = 6J+s.
```
Thus changing the shape but holding the total index fixed preserves exactly the same sets of outputs after an affine change, not just the parity or density. In particular, the only local obstruction in any modulus M with total s sufficiently large is gcd(4,M)|(N−s) for seven octahedra, and gcd(6,M)|(N−s) for nine cubes. This is a fixed-total-index statement, not Pollock's global theorem.

## Explicit sharp-order dyadic coverage in one chart

The [paired triangular and square rail theorem](https://github.com/eliottcassidy2000/math/blob/7276ee092d9a83fc99f497d21a6d77f7f35dc5f3/research/pollock-petersen-two-rails-fixed-height-square-root-dyadic.md) covers every residue modulo 2^j with exactly five indices x_i≥1 summing to s′ whenever j≥5 and s′≥18·2^ceil((j−2)/2)+2. It uses one chart for all residues at that fixed s′.

For seven octahedra modulo 2^k, k≥7, put j=k−2 and append two indices equal to 1. These contribute two to s and zero to J. Hence for any
```
s ≥ 18·2^ceil((k−4)/2)+4
```
every N ≡ s mod 4 is attained modulo 2^k with seven **positive** octahedra at the exact total index s. No other residue can be attained at that fixed s. If s can be chosen in a window of four consecutive allowed values, every residue is consequently attainable. For nine cubes modulo 2^k, k≥6, use j=k−1 and append four indices equal to 1. For
```
s ≥ 18·2^ceil((k−3)/2)+6
```
exactly the residues N ≡ s mod 2 are attained by nine positive cubes at the fixed s, again with one chart, since 6/2=3 is a unit at 2. For both shapes the square-root exponent cannot be improved within one fixed two-pair chart: two offsets have at most (s/4)^2 unordered choices and must cover the 2^j classes of J. This restriction is about a fixed chart, not all possible representations.

For an arbitrary modulus let d=4 for octahedra or 6 for cubes, and g=gcd(d,M). If g divides N−s, divide by g and solve dJ≡N−s mod M for the required J class modulo M/g. The signed line and positive lifting in the linked theorem cover that class at its fixed smaller index sum once s≥30(M/g)+5 plus the number of appended singletons. Necessity was the affine identity.

## The polygonal/simplex dictionary with the second moment retained

For the standard icosahedral and dodecahedral forms I(x)=x(5x²−5x+2)/2 and D(x)=x(9x²−9x+2)/2, also keep Q=Σx_i². The exact five-family transform is
```
tetrahedral   J
cube          6J+s
octahedral    4J+s
icosahedral   15J+(7s−5Q)/2
dodecahedral  27J+(11s−9Q)/2
```
At fixed (s,Q) it identifies the supported values by an affine map with slopes 1,6,4,15,27 respectively. For example an adjacent tetrahedral pair on one fixed moment fiber is *exactly* a gap 4 in the octahedral read and gaps 15 and 27 in the icosahedral and dodecahedral reads, with the same two index lists. The half-integral offsets above are integers because Q≡s mod 2. This repackages the familys' familiar polynomial expressions into a moment-preserving comparison; it does not make the unconstrained integer coverings equivalent. The cubic term and the two lower moments cannot be interchanged without preserving the marked fiber.
