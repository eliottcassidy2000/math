# The integer tetrahedral frieze has an exact Pell gap

The [real determinant-distortion theorem](https://github.com/eliottcassidy2000/math/blob/7d9e0779b56338e72612066142163934635b6795/research/tournament-frieze-sharp-determinant-distortion-golden-pentagon.md) gives a ratio √2 for four projective directions, but no integral chart attains that irrational ratio. The exact integer correction is stronger than rounding up the irrational bound:

```
P² ≥ 2Q² + Q,
```

where Q and P are the smallest and largest of the six absolute integer determinants, and Q>0. Equality holds for infinitely many primitive lattice charts, and the equality scales are exactly Q=u² where v²−2u²=1 with u,v>0.

Put the rays in cyclic order and read the four edge brackets a,b,c,d and the two crossing diagonal brackets e,f. The frieze is ef=ac+bd, all six quantities are positive integers, and all lie in [Q,P]. If any of a,b,c,d exceeds Q, then ef≥Q(Q+1)+Q². Otherwise ef=2Q². Here e and f cannot both equal P, since 2Q² is not a square. Hence P(P−1)≥2Q² and the asserted lower bound holds strictly. Equality therefore requires e=f=P and exactly one boundary bracket Q+1, the other three Q. The equation is P²=Q(2Q+1). These factors are coprime, so Q=u² and 2Q+1=v². The determinant magnitudes with this pattern are actually attained, not just a numerical frieze: use columns
```
(u,0), (0,u), (−u,v), (−v,u).
```
Their adjacent brackets, including the positive cyclic closing bracket, are (Q,Q,Q+1,Q); both diagonals equal uv. The gcd of all six brackets is 1. The first chart has u=2,v=3, Q=4,P=6. All larger equality scales come from v+u√2=(3+2√2)^j for j≥1. Relabeling and sign switching give the same optimal bound in any of the 48 one-chart labelled four-vertex tournaments.

In particular along the Pell charts `P/Q−√2 = 1/(2√2 Q)+O(Q^−2)`, and no integral chart can improve the leading constant on any subsequence. The obstruction is not merely that a square root is irrational: competing simplex faces force a whole extra product Q once the two equal unit targets are lifted to a common lattice. This is an exact integral refinement of the earlier √2 pseudo-doubling comparison; it does not impose a lattice cost on a different, non-frieze encoding.
