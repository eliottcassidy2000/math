# The optimal integral hexagon, and the exact rational size cutoff

The [determinant-spread theorem](https://github.com/eliottcassidy2000/math/blob/7d9e0779b56338e72612066142163934635b6795/research/tournament-frieze-sharp-determinant-distortion-golden-pentagon.md) gives the optimal real spread of an n-ray frieze and its equality family. The [integer tetrahedron](https://github.com/eliottcassidy2000/math/blob/9b7b9ac16a6f3d04f51aaf0fc0b0df2a22464618/research/integer-tetrahedral-frieze-sharp-pell-gap.md) and [golden pentagon](https://github.com/eliottcassidy2000/math/blob/83e8b154fb13002161b0df63e6acccb827ca67cd/research/integer-golden-pentagon-sharp-fibonacci-frieze-gap.md) cannot reach equality. The next size does: the first integral optimal hexagon has minimum bracket 2 and maximum bracket 4. Among n≥3, **exact rational equality is possible exactly at n=3 and n=6**.

## Rational cutoff

In any optimal real chart let Q be its common adjacent bracket magnitude. The length-two brackets alternate between two numbers with geometric mean 2Q cos(π/n); they coincide when n is odd. Rational brackets would make 4cos²(π/n) rational. But 4cos²(π/n)=2+ζ+ζ⁻¹ for the primitive nth root ζ, hence is an algebraic integer. For finite n≥3 it lies in [1,4), so it must be 1, 2, or 3. Strict monotonicity in n gives n=3,4,6 respectively. At n=4 the alternate scaling is disallowed by the equality theorem and the length-two bracket is Q√2, not rational. At n=3 the columns (1,0),(0,1),(−1,1) have all three magnitudes one. The hexagonal construction below finishes the rational and integral cutoff.

## Exact integer scales at n=6

For an optimal hexagon the adjacent magnitudes are Q, the opposite magnitudes are 2Q, and the length-two magnitudes alternate between integers A,B with
```
AB = 3Q²,   3Q/2 ≤ A,B ≤ 2Q.
```
Indeed the product follows from the real equality recurrence, and bounds follow from the maximum 2Q and the product. Conversely these arithmetic conditions suffice: choose the real alternate scale to make the alternating brackets A and B, and rescale the adjacent bracket to Q. Every bracket is then integral. To see that integral brackets give integral columns, take the rational two-plane spanned by the rows of a real realizing matrix; it is rational because reconstruction using any nonzero bracket pivot is rational. Its saturated lattice in Z^6 has an integral basis with primitive wedge, since a saturated sublattice is a direct summand. The integral bracket vector is an integer multiple of this primitive wedge. Multiplying one basis row by that integer produces exactly the designated bracket vector. This proves the iff without needing the real alternate stretching factor itself to be rational.

At Q=1 there are no A,B in [3/2,2] with product 3. At Q=2 take (A,B)=(3,4); the explicit columns
```
(1,0), (0,2), (−1,3), (−2,4), (−2,3), (−2,2)
```
have adjacent magnitude 2, alternating length-two magnitudes 3,4, and opposite magnitude 4. Every even Q works by the same pair (3Q/2,2Q), and some odd Q work (e.g. Q=15, A=25, B=27). Thus equality at six is not a limit along Pell or Fibonacci charts: the two alternating bracket types provide an actual integral degree of freedom. This is a projective-frieze statement; neither the full simplex Gram nor a perfect Mondrian tiling is forced.

## Exact first-chart check
```js
const v=[[1,0],[0,2],[-1,3],[-2,4],[-2,3],[-2,2]];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
 const a=Math.abs(v[i][0]*v[j][1]-v[i][1]*v[j][0]), d=j-i;
 const expected=d===1||d===5?2:d===3?4:i%2?4:3;
 if(a!==expected)throw Error([i,j,a,expected]);
}
```
