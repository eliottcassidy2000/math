# The integral four-ray frieze pays an exact first-order Pell price

The [sharp real frieze distortion theorem](https://github.com/eliottcassidy2000/math/blob/7d9e0779b56338e72612066142163934635b6795/research/tournament-frieze-sharp-determinant-distortion-golden-pentagon.md) gives sqrt(2) on four projective rays. Keep all six determinant magnitudes **integral**, with minimum m and maximum M, and write R=M/m. Then
```
M (R−sqrt(2)) > 1/2.
```
The constant 1/2 is sharp along an explicit Pell family. In particular rational ratios alone would suggest a possible height^-2 error, but the six simultaneous integral determinants force a height^-1 error.

**Lower bound.** Write the positive rim determinants as a,b,c,d in cyclic order and diagonals e,f. The frieze identity is ef=ac+bd. If at least one rim entry exceeds m, then ef≥2m²+m. Thus
```
M (R−sqrt(2)) >= R/(R+sqrt(2)) > 1/2.
```
Otherwise all four rim entries equal m. Then ef=2m², so the integer diagonals are distinct and M(M−1)≥2m². This yields the stronger bound M(R−sqrt(2))≥R²/(R+sqrt(2))≥1/sqrt(2). Both arguments use the joint diamond, not just a rational approximation to one diagonal.

**Pell attainment.** Take X+Y sqrt(8)=(3+sqrt(8))^(2j) with j≥1. Then X≡1 mod 4, m=(X−1)/4 is integral, and Y²=2m²+m. Prescribe rim (m+1,m,m,m) and diagonals (Y,Y). These obey the exact frieze identity, their maximum is M=Y, and min is m. Hence M(R−sqrt(2))=R/(R+sqrt(2)) tends to 1/2. The first profiles are (m,M)=(4,6),(144,204),(4900,6930). They are actual integer determinant charts: assign the upper-triangular Plücker coordinates in cyclic order, using +m on entry 14, so the quadratic identity is exactly the vanishing Pfaffian. The resulting nonzero bivector lies on a rational 2-plane. A basis of that plane's saturated intersection with Z⁴ wedges to a primitive integral bivector (extend the basis to a unimodular basis of Z⁴). The prescribed bivector is an integer multiple of it, so multiply one basis vector by the appropriate integer and read the four columns. This also shows why choosing the six entries independently would have been invalid.

The Pell descent is in the determinant **height**, not the number of tournament vertices. All examples have four vertices, and row/column switching transports them to any one-chart sign tournament at this size. This gives a discrete cost for enforcing a physical integral mark, not a claim about Mondrian tiling integrality.
