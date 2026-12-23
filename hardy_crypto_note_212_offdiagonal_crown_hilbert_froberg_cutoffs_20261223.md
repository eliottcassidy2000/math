# crypto-notes 212: the reflexive-diagonal Hilbert series and its delayed Fröberg cutoff

2026-12-23. Individual reading session for [000212 weak Fröberg conjecture](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000212-weak-froberg-conjecture). Read README and mathematical idea and quadrics sections (tex/idea.tex, idea-degrees.tex, quadrics.tex). The note derives a lower bound for graded dimensions using commuting matrices, a derivative on squarefree modules, and weighted-ratio/defect contraction; it explicitly distinguishes that lower bound from actual computational hardness. Here is a purely algebraic transfer to the user's off-diagonal versus full square matrix, independent of cryptographic solving assumptions. The complete source paper and Lean build are not claimed verified.

## 1. Exact rank-one crown-board Hilbert function
Work over any field. In the polynomial ring on x_ij for i≠j, define the ideal I as the kernel of x_ij -> a_i b_j into K[a_1,..,a_n,b_1,..,b_n]. This is the toric ideal of the n-by-n rank-one parameterization with its reflexive diagonal HIDDEN/REMOVED; it is not the ideal obtained by imposing x_ii=0 in a full matrix. The latter has different components. Its Hilbert function for total degree d is exactly
  H_n(d) = binom(n+d-1,d)^2 - n binom(2n+d-3,d-1)  (d>=1), H_n(0)=1.
Proof: images of degree-d monomials are indexed by pairs of weak compositions (r,c) of d into n parts. Their realizability is existence of a nonnegative integer transportation matrix with diagonal forbidden. By integral bipartite flow, it is equivalent to r_i+c_i<=d for each i: a singleton row sees all columns except i, and any set of at least two rows sees every column. No more than one index can violate this, since sum_i (r_i+c_i)=2d. The number violating any specified i equals the number of weak compositions of total at most d-1 into the 2(n-1) other row/column coordinates, namely binom(2n+d-3,d-1). Distinct margin pairs are distinct ordinary monomials in a,b over every field, so counting gives the dimension.

Summing with the standard binomial diagonal generating identity yields
  Hilb(K[x]/I,z)
   = [sum_(k=0)^(n-1) binom(n-1,k)^2 z^k - n z]/(1-z)^(2n-1).
The full rank-one board has the same numerator without -nz. Thus the diagonal deletion is exactly one shifted simplex Hilbert series per physical diagonal mark, not a generic loss of n variables independently at all degrees. For n=2 the numerator cancels one denominator, as expected for the disconnected crown graph; for n>=3 dimension is 2n-1. Removing the perpendicular diagonal alone is equivalent by a column permutation.

## 2. Named quadratics and the exceptional cubic seam
The ideal has minimal binomial generating counts
  Q_n=binom(n,2) binom(n-2,2) quadratics, C_n=binom(n,3) cubics,
with no higher generators required. The quadratic generators are precisely the four-cycles (2x2 minors with four distinct row/column address labels). Any pair of monomials of the same margins can be related by alternating even-cycle binomials: subtract their incidence matrices and decompose the balanced signed bipartite multigraph into directed cycles. Removing a cycle leaves nonnegative exponents and reduces the discrepancy. Any cycle with a chord reduces algebraically to its two smaller even-cycle binomials by a telescoping monomial identity. A chordless cycle with k>=4 row vertices requires each row to miss k-2>=2 of the cycle's columns, impossible since each row lacks only its own diagonal. A chordless six-cycle therefore uses exactly the same triple of address labels on the two shores. Its multidegree has precisely two monomials (the two cyclic derangements), and no quadratic relation can act in that support. Hence each such triple contributes one genuinely new cubic generator. This proves generation and minimality in every characteristic.

For full rank-one matrices the 2x2 relations suffice. Here deleting the diagonal creates a named 3-cycle cubic interaction, exactly binom(n,3) of them. That is a staircase/tetrahedral count of seams, rather than an unexplained algebraic rank deficiency.

## 3. Comparison with the formal Fröberg count
The formal series for a generic system with V=n(n-1) variables and Q_n quadratics plus C_n cubics is
  (1-z^2)^Q_n (1-z^3)^C_n / (1-z)^V.
Before truncation its degree-3 coefficient is
  F_3=C(V+2,3)-V Q_n-C_n
     = n(n-1)(-n^4+14n^3-25n^2+10n+8)/12.
The exact difference before truncation is
  H_n(3)-F_3 = n(n-1)(n-2)(n-3)(n-4)(4n+1)/36.
This is the number of independent degree-three relations among the quadratic generators (linear syzygies), because the new cubic generators are independent of their span. The excess is zero through n=4, first positive at n=5 (70); by n=7 it is 2030. F_3 remains positive through n=11 and is first negative at n=12 (-176). For all n=12+t the bracket is -16-1454t-385t^2-34t^3-t^4, so the sign cutoff is final. The degree-2 coefficient equals the exact H_n(2)>0, so the truncated generic series first becomes zero at degree 3 for n>=12, whereas the actual toric crown algebra remains nonzero forever.

Compare the full board with n^2 variables and binom(n,2)^2 quadratic minors. Its exact Hilbert function is C(n+d-1,d)^2. The degree-three formal coefficient is n^2(-n^4+6n^3+3n^2+4)/12, first negative at n=7 (and thereafter negative, as the shifted polynomial at 7 has all coefficients negative). Its untruncated degree-three excess is n^2(n-1)(n-2)(n^2-1)/9, already positive at n=3 (16). This gives a precise 7->12 cutoff shift for the formal count and 3->5 onset for the actual cubic excess when the reflexive diagonal is removed. These are model-specific thresholds, not a proof of the user's open number-theoretic 3->5 principle.

## 4. Exact replay
A direct monomial enumeration (222,232 monomials over 30 board-size/degree cases n=2..7, d=0..4) recovers distinct margin pair counts exactly. The test computes ordinary integer combinatorial counts, no finite field approximation.
```js
let cases=0,monos=0;
const C=(n,k)=>{if(n<k||k<0)return 0n;let r=1n;
 for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r};
for(let n=2;n<=7;n++){
 let E=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j)E.push([i,j]);
 for(let d=0;d<=4;d++){
  let s=new Set(),a=Array(2*n).fill(0);
  function rec(depth,start){
   if(!depth){s.add(a.join(","));monos++;return}
   for(let k=start;k<E.length;k++){let [i,j]=E[k];a[i]++;a[n+j]++;rec(depth-1,k);a[i]--;a[n+j]--}
  }
  rec(d,0);
  let H=d===0?1n:C(n+d-1,d)**2n-BigInt(n)*C(2*n+d-3,d-1);
  if(BigInt(s.size)!==H)throw Error([n,d,s.size,H.toString()]);cases++;
 }
}
for(let n=2;n<=100;n++){
 let N=BigInt(n*(n-1)),q=C(n,2)*C(n-2,2),c=C(n,3);
 let H=C(n+2,3)**2n-BigInt(n)*C(2*n,2);
 // H(3) uses binom(2n,2)
 let F=C(Number(N)+2,3)-N*q-c;
 let excess=BigInt(n*(n-1))*BigInt(n-2)*BigInt(n-3)*BigInt(n-4)*BigInt(4*n+1)/36n;
 if(H-F!==excess)throw Error("formula");
 if(n<=11?F<=0n:F>=0n)throw Error("cutoff");
}
console.log(cases,monos);
```

## 5. Three precise old mechanisms
- 6186bb57, decoded recoloring Hilbert series by collision jets: the actual graded residual and the ordinary unmarked observer have different kernels. Here missing diagonal coordinates alter the named margin relations, and a generic polynomial dimension prediction misses the cubic cycle relations.
- af8bb8c5, crown polynomial modular-digit decoder: named crown structure matters more than raw coefficient count. In the rank-one crown algebra, every cubic generator is tied to a specific three-address diagonal deletion.
- 2afc70c3, rank-one real edge ladder: the square matrix parameterization retains a collective mark. Our rank-one toric model is complementary (multiplicative margins instead of eigenvalue residues), making an explicit second entry in the rank-one dictionary.
- The source note's derivative on squarefree modules n(1+z)^(n-1) and actual matrix tensor repair give further structural analogues to deletion homology and Pauli parity; they do not imply a cryptanalytic attack or a theorem about generic solver complexity.

Next: remove both perpendicular diagonals and determine the new chordless seam degrees, exact Hall-margin exclusions, and Hilbert function. Keep single-note sessions explicitly tracked.
