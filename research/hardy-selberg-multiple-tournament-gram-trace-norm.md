# A cyclic family of tournament Gram reads has an exact trace-norm budget

This extends the [two-register skew-contrast theorem](https://github.com/eliottcassidy2000/math/blob/d41d99156db952e0763f971f352337d9a1e3f29d/research/littlewood-selberg-tournament-gram-sharp-cross-signal.md). It is a finite Gram theorem; it assumes nothing about the arithmetic realizability of its target matrices.

Let A be a nonzero real skew q×q observer matrix (which registers interrogate which other registers), and S a nonzero real skew m×m signal matrix, for instance the signed adjacency of a named tournament. Each register consists of m orthonormal vectors. From register i to register j require the skew part of the cross Gram block to be ε A_ij S; the symmetric part of every cross block is free. For a vertex-transitive observer A, the sharp ceiling is

    ε_max = q / ( ||A||_* · ||S|| ),

where the star norm is the sum of singular values and the unstarred norm is the largest singular value. Vertex transitivity here means permutation symmetries preserve the signed observer matrix, not just its support. More generally the formula is sharp whenever diag(sqrt(−A²)) is constant; every observer obeys the same trace upper bound.

## Reduction for arbitrary A

Write each cross block as T_ij + ε A_ij S, where T_ij are real symmetric matrices and T_ji=T_ij; the diagonal blocks are I. Compress a feasible Gram matrix against a complex unit eigenvector w of the Hermitian iS at eigenvalue ||S||. The matrix of compressed symmetric parts B has entries w* T_ij w, hence is real symmetric and has unit diagonal. The compression and its complex conjugate give B≽±i ε||S|| A. Conversely any real symmetric B with unit diagonal satisfying these inequalities supplies a feasible Gram matrix B⊗I+ε A⊗S, by diagonalizing iS and taking a convex combination of the two inequalities at each eigenvalue. Thus the reduction is exact even when A is not symmetric under relabelling.

In a unitary eigenbasis of iA the two inequalities force each diagonal entry of the rotated B to be at least ε||S|| times the absolute value of the corresponding eigenvalue. Summing gives q≥ε||S||||A||_*. For constant diag(sqrt(−A²)), use B=q sqrt(−A²)/||A||_*; it is real, has the right diagonal, and meets both inequalities at the ceiling. A vertex-transitive preserved relabelling action makes that diagonal constant by functional calculus. Strict feasibility at smaller ε follows by mixing the extremizing full Gram matrix with the identity.

## Triangles, pentagons, and why symmetric parts now matter

For the directed q-cycle, q≥3, Fourier eigenvalues of iA have absolute values 2|sin(2πk/q)|. The ceiling in units of 1/||S|| is √3/2 for a directed triangle, about 0.812299 for a directed pentagon, and tends to π/4 on long directed cycles by the Riemann sum. For the full cyclic five-vertex tournament (steps 1 and 2), it is about 0.657164. With symmetric cross parts forced to zero the ceiling is only 1/(||A||||S||), a factor 2/3 of the optimal value on the triangle. This is why the two-register finding that symmetric parts cannot help is not a rule for a cyclic collection of registers.

```javascript
function normLimit(q,steps){
 const a=Array.from({length:q},(_,k)=>2*steps.reduce((s,j)=>s+Math.sin(2*Math.PI*k*j/q),0))
 const T=a.reduce((s,x)=>s+Math.abs(x),0)
 const ce=q/T
 const B=a.map(x=>ce*Math.abs(x))
 if(Math.abs(B.reduce((s,x)=>s+x,0)-q)>1e-9)throw Error('diagonal')
 for(const y of [-1,-.5,0,.2,1])if(B.some((b,k)=>b-y*ce*a[k]<-1e-12))throw Error('PSD')
 return ce
}
const rows=[[2,1],[3,normLimit(3,[1])],[5,normLimit(5,[1])],[7,normLimit(7,[1])],[101,normLimit(101,[1])],[5,normLimit(5,[1,2])]]
if(Math.abs(rows[1][1]-Math.sqrt(3)/2)>1e-12)throw Error('triangle')
return rows
```
