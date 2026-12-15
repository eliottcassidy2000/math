# Primitive turn hexagons sharpen the small-inverse-drift periodic bound

Keep the hypotheses of the [projective-turn bound](https://github.com/eliottcassidy2000/math/commit/b45e19d4d3587cbaeac501eff0cac04d48dcbd5e): strict mixed q-periodic signs and a flat nonzero first-fold residue. The q−1 zero indices fit in a block interval of width n, and C is the nonzero signed period sum modulo q. Let D be the positive least absolute representative of either sign of (2C)^(-1) mod q.

In the regime 1≤D≤n, replace the square primitive-direction count by the actual hexagon. The resulting bound, in addition to the ordinary reflected-turn count, is
```
q−5 ≤ (9/π²)(n+2D)^2 + O((n+D) log(2+n+D)) + (3n²+5n)/(2D).
```
In particular at any **fixed D** the number of input primes is at most
```
q² − [1/sqrt(9/π²+3/(2D)) + o(1)] q^(3/2).
```
For D=1 the coefficient of the saving is about **0.644**, stronger than the uniform 1/√3. Along the intermediate regime D→∞ and D=o(n), the saving coefficient tends to **π/3**. These are restricted sign-template bounds, not claims about arbitrary prime signs.

## Count the primitive rays inside a hexagon

At a turn, the projective datum determining its phase is the direction of (s−a,s−b), where s=±D and a,b are the two increments. In the legal stencil |a|,|b|,|a+b|≤n. Hence the direction vector belongs to the *symmetric* lattice hexagon
```
H_L = {|x|, |y|, |x+y| ≤ L},    L=n+2D.
```
Dividing by the gcd stays in H_L, since H_L is convex and contains zero. The gcd is invertible modulo q: each nonzero coordinate is bounded in magnitude by n+D≤2n<q in the nontrivial interval regime. Then opposite primitive vectors are one projective direction. Any further collisions modulo q only reduce the phase count.

The number of lattice points in H_L is 3L²+3L+1 for integral L. Möbius inversion on the coordinate gcd, with the origin removed, gives
```
number of primitive unoriented rays
= (1/2) Σ_(j≤L) μ(j) [3 floor(L/j)^2 + 3 floor(L/j)]
= (9/π²)L² + O(L log(2L)).
```
The error follows by summing O(L/j) and bounding the tail of Σ μ(j)/j²; its value is 6/π² by the Euler product. This uses the phase only to identify a projective ray, not the full ordering of turns.

For straight segments retain the [reflected entrance debit](https://github.com/eliottcassidy2000/math/commit/b45e19d4d3587cbaeac501eff0cac04d48dcbd5e): reflection pairs have the same entrance phase and the same length allowance, giving at most (3n²+5n)/(2D) straight triples. Of at least q−5 valid triples, every one is either a turn or a straight triple. Combine the two estimates. If n is not o(q), the input-prime conclusion is already stronger at order q². Otherwise the resulting lower bound on n and the original first-zero inequality t<q²−qn give the claims.

A first local inverse check also restricts the class that still needs the uniform argument: after moving the exceptional phase to zero, the legal triple at phase 1 gives 2s≡3b−a (mod q). Therefore the least absolute residue of C^(-1) is at most 4n. This does not put D itself in the small branch, because halving modulo q may land near q/2. The large branch and the ordered compatibility of consecutive turn directions remain separate problems.
