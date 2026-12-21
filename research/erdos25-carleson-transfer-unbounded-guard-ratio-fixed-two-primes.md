# Erdős #25: unbounded whole-row guard ratio with the two fixed core primes 2 and 3

**Scope:** an obstruction to a particular divisor-guard proof strategy, not to logarithmic density. The [rank-one construction](https://github.com/eliottcassidy2000/math/blob/b76f9f6a90ab777343f9680b8aaae2cf5d6dfbb3/research/erdos25-crossing-product-guard-exponential-obstruction.md) gives a gap that grows with the number of banks. Without rank one there is **no finite guard-price/Haar-mass bound even with cores restricted to 2^i 3^j**. This follows by carrying the classical dyadic Carleson box/union separation to actual residue cylinders, including all intermediate ternary guard levels.

## Imported input

Use Carleson's finite dyadic rectangle families in the unit square, in the form recorded by [Holmes, Psaromiligkos and Volberg, §2](https://arxiv.org/pdf/1903.02478#page=8): the sum of rectangle areas is 1, the sum over rectangles contained in an arbitrary dyadic box is at most C_0 times that box's area, and C_0 times the union area can be arbitrarily small. Equivalently the ratio of total area to box norm times union area is unbounded. These are the classical dyadic families; the transport below is needed for the two coprime prime factors of an arithmetic cylinder.

## Keep every guard, not just the macro-depths

Identify the horizontal dyadic bits with 2-adic digits. On the vertical side choose an integer block length M, set q=3^M, and read each block of M ternary digits as a binary label by partitioning its q values into classes of sizes (q−1)/2 and (q+1)/2. The lift of a vertical dyadic word of length k is the union of all ternary cylinders of depth kM with that label word. Each dyadic rectangle R thus lifts to disjoint actual cylinders; assign to each component its Haar area divided by 4C_0 as charge.

Let L bound the vertical depths in the original finite family and choose q≥2L (and q≥3). On any event of the first L binary labels, the new Haar measure is between 1/2 and 2 times the fair product measure, because the ratio on each label is between 1−1/q and 1+1/q. Therefore the total lifted charge is at least 1/(8C_0) and the lifted core union has Haar mass at most twice the original union area.

For an arbitrary arithmetic core cylinder G with horizontal depth i and vertical depth n, take the dyadic box B specified by the first i horizontal bits and the first floor(n/M) complete vertical labels of G. If a component of a lifted rectangle lies wholly inside G, its source rectangle lies inside B; this includes the case of a cut at an intermediate ternary digit. Under Haar conditioned on G, the unfinished block (if any) can give *arbitrary* odds for the next binary label, costing at most a factor 2 against the fair conditional law in B. All the later complete blocks together cost at most a further factor 2. Hence, for every source R⊆B, its conditional lifted event has probability at most 4|R|/|B|. The charges of components wholly contained in G are at most
```
μ(G)/(4 C_0) · sum_{R⊆B} 4 |R|/|B| <= μ(G).
```
This checks **every** possible core-only divisor guard, not only the guards aligned to complete blocks. The use of bounded distortion here depends on the original depth being finite; we do not claim a fixed ternary block length simulates the infinite fair tree.

## Turn the charge into physical rows

For each lifted component choose a disjoint finite list of fresh private primes, different from 2 and 3, whose reciprocals sum to at least 1/(4C_0). Use the component's residue on its core and any residue modulo each private prime. Each modulus is the product of the core modulus and its unique private prime, hence distinct. Split the component's charge across its rows in proportion to their reciprocal moduli; it assigns no row more charge than its own reciprocal modulus.

A divisor guard containing a private prime can protect at most its owner row and pays at least that row's charge. A core-only guard pays for all its contained charges by the box inequality just established. Thus every bank covering the rows individually has cost at least 1/(8C_0). The actual unactivated Haar union lies inside the lifted core union, so its mass is at most twice the original dyadic union area. The cost-to-mass ratio is at least 1/(16C_0 |union R|), which is unbounded with just the fixed primes 2 and 3.

The rows are finite, so their actual activated union has natural density. This shows that no universal constant in the laminar whole-row guard inequality survives arbitrary crossings, **even at core prime rank two**. A crossing proof must use a different budget, or an arithmetic constraint that excludes these branch patterns. It cannot merely replace the laminar constant by another dimension-two constant. The argument does not lower-bound every kind of cover of a row by smaller pieces.
