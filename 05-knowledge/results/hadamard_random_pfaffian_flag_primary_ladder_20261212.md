# A random gluing flag reads the Pfaffian invariant-factor ladder

This combines [Euler's physical deletion ladder](euler_half_characteristic_two_vertex_full_krylov_divisor_20261212.md) and [his two-vertex random-chart law](euler_half_characteristic_two_vertex_random_gcd_primary_law_20261212.md). The result is for controlled mixed differences, not for a chain of successive random graph extensions.

Let K be the alternating pencil of the hidden core and P its Pfaffian, over F_q with q even. Write G_r for the product of the paired Smith factors after discarding the r largest. One random flag of 2r spoke columns produces r mixed reports. At each irreducible p dividing P there is a designated report with an exact probability of reaching v_p(G_r), independent across p. One can compute every report and take a gcd without knowing which was designated.

Put Q=q^deg(p), and let s be the smaller of r and the number of positive paired lengths at p. The designated report is the prefix with 2s spokes. Write L for the sth largest paired length, a for the number of pairs of length >L, b for the number of pairs of length L, and t=s−a. Its success probability is
```
 C_p = product(j=2t+1,...,2s) (1-Q^(-j))
       * product(i=0,...,t-1) [(1-Q^(-2(b-i))) (1-Q^(-(2i+1)))].
```
For s=1, this is (1−Q^(-2b))(1−Q^(-1)), the two-spoke formula. For four binary spokes, two tied longest pairs give 20160/65536; three tied longest pairs give about 0.40375. A top pair strictly longer than two runner-up pairs instead gives about 0.38452. This is sensitive to ties at the actual cutoff, not just a total rank.

## Physical read and leading valuation

For each even prefix U of the flag, let each new vertex independently switch its old-contact vector between zero and its column of U. Keep new-new edges fixed. Sum the resulting half-polynomials with the alternating difference signs (in characteristic two these signs are all +). This keeps just the terms linear in every spoke column: each new vertex must be matched to an old vertex. Equivalently the mixed difference is P Pf(U^T K^(-1) U). In odd order embed each column with a zero in the artificial border coordinate. The same formula follows by expanding the augmented pencil, or from the Pfaffian Schur complement: affine fixed contacts and new-new edges disappear in the mixed difference. The physical gcd can include P, obtained by one joining-edge toggle.

Reduce the pencil by congruence over the local ring at p into pairs whose entries are units times p^ell, absorbing the units. The inverse is the paired reciprocal form. The Pfaffian minor summation (or matching expansion) of its restriction to the spokes sums determinants on selected whole pairs times the product of their reciprocal entries. At the maximal pole, only selections containing all a longer pairs and any t of the b tied pairs survive. The corresponding residues of the usable columns are uniform independent coordinates over F_Q. To see this despite drawing physical columns over F_q, the singular Smith coordinates at a root can be read as evaluations against a basis of ker K(root). After removing the odd border hyperbolic plane, these are the left or right eigenvectors of the linear symplectic pencil, up to its fixed nondegenerate pairing. Across chosen roots and their Galois conjugates they are jointly independent since eigenspaces at distinct roots are independent. The evaluation map onto the product of the residue coordinate spaces is therefore surjective by extension of scalars and descent. In odd order, columns with artificial coordinate zero still surject: the read contains the entire dot-orthogonal complement of the all-ones vector, and the border hyperbolic plane can be split off without changing these coordinates on columns restricted to that complement.

To get a nonzero coefficient, the 2a longer-pair columns among the 2s rows must have full rank. This costs the first product. Conditional on full rank, row-reduce them to a coordinate frame. The remaining 2t rows of the tied block are still uniform independent. Their symplectic Gram matrix is invertible exactly when they form an ordered basis of a nondegenerate 2t-subspace of the 2b-space. The number of those subspaces is |Sp(2b,Q)|/[|Sp(2t,Q)||Sp(2b−2t,Q)|]; multiply by |GL(2t,Q)| and divide by Q^(4bt). Canceling gives the second product. When r>s, using only the s-prefix at p already discards every positive paired length.

## Size-independent and sharp flag bounds

Take j independent flags. The probability that the designated reads suffice simultaneously is product_(p|P) [1−(1−C_p)^j]. The actual gcd can also succeed using nondesignated reads. Since b>=t, C_p >= product_(i=1,...,2s)(1−Q^(-i)) >= c(Q,r):=product_(i=1,...,2r)(1−Q^(-i)). Hence for j>=2 the size-uniform lower bound is the convergent product over all monic irreducibles of [1−(1−c(Q,r))^j]. Even replacing 2r by infinity gives an order- and depth-uniform lower bound, because 1−c(Q,infinity) <= 1/(Q−1) and the number of degree-d irreducibles is at most q^d/d. For fixed r this bound is sharp for this mixed-prefix gcd scheme: take r identical length-one pairs at each irreducible up to a growing degree cutoff. Then only the 2r-prefix can reach the target valuation at each p, and C_p=c(Q,r). Those symplectic pencils are physically realized: on each F_Q pair use the trace of the standard alternating form and multiplication by a root as the self-adjoint operator; take their orthogonal sum and identify the form with I+11^T in even order.

The two-vertex histogram can recover mixed lengths statistically; this stronger-spoke flag instead reaches the successive invariant-factor divisors directly, without inverting a histogram. The difference between them is which information is sampled and which is extracted algebraically.

## Replay

Binary leading coefficients: 135,184 exhaustive matrices across four cases, plus three samples of 100,000. The replay computes the coefficient by its determinant expansion, not by testing Gram invertibility.

```js
const out=[];
for (const [r,a,b] of [[1,0,1],[1,0,3],[2,0,2],[2,1,1],[2,0,3],[2,1,2],[3,0,3]]) {
 const w=2*(a+b),n=2*r, base=1<<w;
 const full=w*n<=16, masks=[];
 for(let mask=0;mask<base;mask++){const J=[];let ok=true;for(let j=0;j<w;j+=2){const z=(mask>>j)&3;if(z===3)J.push(j,j+1);else if(z!==0||j<2*a){ok=false;break;}}if(ok&&J.length===n)masks.push(J);}
 function det(rows,J){const A=rows.slice(); for(let d=0;d<J.length;d++){const h=J[d];let j=d;while(j<A.length&&!(A[j]>>h&1))j++;if(j===A.length)return 0;[A[j],A[d]]=[A[d],A[j]];for(let i=d+1;i<A.length;i++)if(A[i]>>h&1)A[i]^=A[d];}return 1;}
 let seed=101;const rand=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed&(base-1);};
 const total=full?2**(w*n):100000;let good=0;
 for(let z=0;z<total;z++){const rows=Array.from({length:n},(_,i)=>full?(z>>>(i*w))&(base-1):rand());let v=0;for(const J of masks)v^=det(rows,J);good+=v;}
 const t=r-a;let prob=1;
 for(let j=2*t+1;j<=2*r;j++)prob*=1-2**(-j);
 for(let i=0;i<t;i++)prob*=(1-2**(-2*(b-i)))*(1-2**(-2*i-1));
 if(full&&good!==prob*total)throw Error(JSON.stringify([r,a,b,good,prob]));
 if(!full&&Math.abs(good/total-prob)>0.01)throw Error("sample");
 out.push({r,a,b,full,total,good,prob});
}
console.log(out);
```
