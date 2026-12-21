# Cyclic torsion costs no leading constant for rank-one weighted cores

The weighted [prism dual benchmark](https://github.com/eliottcassidy2000/math/blob/41e53cfb04831c97e00b3e582aa75516b8011179/research/weil-gilbreath-all-prism-bipyramid-weight-asymptotic.md) uses an integral reduced Laplacian. The nonplanar [seven-label relaxation](https://github.com/eliottcassidy2000/math/blob/32966bbfd030c31f1eda4f050486570f72bc15be/research/riemann-gilbreath-seven-label-exact-tree-relaxation.md) would need to retain the physical cotree condition. **Cyclicity is not an additional leading-order obstacle on any fixed realizable weighted core with a unimodular common-basis specialization.** This applies to all prisms, independently of the number of thin labels.

## Density lemma

Let M(x)=M_0+Σ x_i u_i v_i^T be a d-by-d integral matrix pencil with rank-at-most-one variable directions. Suppose det M is not identically zero, and there is an integral specialization with determinant ±1. Then in every fixed bounded box of positive volume, a positive proportion of lattice points in its dilates give full-rank M and cyclic cokernel. Equivalently, cyclic cokernel weights can approach every prescribed relative nonnegative weight vector as closely as desired at all sufficiently large scales, without a requirement that their sum be exactly a prescribed integer.

To prove this, d=1 is immediate. For d≥2 let Z be the locus where all (d−1)-minors vanish. By rank-one dependence the determinant has degree at most one in each variable: any two columns both contributed by the same variable are proportional. It is consequently squarefree in characteristic zero, because the square of any nonconstant factor would have degree at least two in some variable. On Z both the determinant and all of its partial derivatives vanish (the derivative is a linear combination of (d−1)-cofactors). The singular locus of a squarefree hypersurface in characteristic zero has codimension at least two, so Z does too. The constant nonzero determinant case is included, since then Z is empty over Q.

For large primes, reduction of the minor locus has O(p^(e−2)) points, where e is the number of weight variables, by the dimension bound for a fixed algebraic set of codimension two. For every prime, the unimodular fixture gives one residue outside the locus. Thus the product Π_p(1−#Z(F_p)/p^e) converges and is positive. For any finite set of primes, the fraction of good points in a dilating box tends to the corresponding partial product by the Chinese remainder theorem. The contribution omitted by the finite-prime sieve tends to zero uniformly in the dilate after sending the prime cutoff to infinity, by the codimension-two geometric sieve ([Bhargava, Theorem 3.3](https://arxiv.org/pdf/1402.0031), the quantitative Ekedahl sieve). Finitely many exceptional reductions are included in the finite-prime step. The nongeneric set det M=0 has density zero over the integers. Finally, Smith form gives cyclic cokernel iff no prime divides all the (d−1)-minors. This proves the density lemma, not merely a statement about avoiding any fixed finite menu of primes.

## Application to the thin-shore model

For a connected graph the pencil is the grounded Laplacian, with M_0=0 and edge directions b_i b_i^T. A spanning tree with edge weights one and all other weights zero has determinant one. In particular the optimum on each prism dual is asymptotically attained by cyclic Smith groups on positive integer weights. Approximate the symmetric optimizing ratio in successively smaller boxes in the positive orthant; the sum of a selected weight vector can be kept below any large budget and its deficit made arbitrarily small relative to that budget. If the ambient color count is to be exact, unused colors may be added without modifying unread relations. This establishes the same leading constant, not a bounded additive error in each weight.

The same argument works for a signed route determinant M=U diag(x) V^T when U,V are integral and their maximal minors are 0 or ±1. By Cauchy–Binet, if the determinant polynomial is nonzero there is a common basis, and setting its weights to one and the others to zero gives ±1. Therefore once a fixed route labeling is physically realizable with independent positive weights and a nonzero determinant, any leading optimum within that same labeling can be approached with cyclic torsion. This does **not** replace the cotree compatibility: in particular it does not certify the nonplanar relaxation winners.

The architecture of the argument is the prime-run lesson in a different setting: a finite local test without a uniform tail is not enough. Here the rank-one determinant forces codimension two and the geometric sieve supplies that tail. No prime pattern or Gilbreath assertion follows.

## Pentagonal example and exact replay

Take the five rim weights first, then the five weights incident to each apex. The vector below has S=1281, determinant 708979988395706, and gcd 1 of the 36 cofactors, so the dual critical group is cyclic. This is an example, not the asymptotic proof.

```js
function det(A){A=A.map(r=>r.map(BigInt));let s=1n,d=1n;
for(let i=0;i<A.length-1;i++){let k=i;while(k<A.length&&!A[k][i])k++;if(k===A.length)return 0n;
if(k!==i){[A[k],A[i]]=[A[i],A[k]];s=-s}
let z=A[i][i];for(let r=i+1;r<A.length;r++)for(let c=i+1;c<A.length;c++)A[r][c]=(A[r][c]*z-A[r][i]*A[i][c])/d;
for(let r=i+1;r<A.length;r++)A[r][i]=0n;d=z;
}return s*A.at(-1).at(-1)}
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a}
function fixture(w){
 const E=[...Array.from({length:5},(_,i)=>[i,(i+1)%5]),...Array.from({length:5},(_,i)=>[i,5]),...Array.from({length:5},(_,i)=>[i,6])];
 const L=Array.from({length:6},()=>Array(6).fill(0));
 E.forEach(([i,j],k)=>{if(i<6)L[i][i]+=w[k];if(j<6)L[j][j]+=w[k];if(i<6&&j<6){L[i][j]-=w[k];L[j][i]-=w[k]}});
 let g=0n;
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)g=gcd(g,det(L.filter((_,k)=>k!==i).map(r=>r.filter((_,k)=>k!==j))));
 return [det(L).toString(),g.toString()]
}
const w=[99,97,100,102,98,79,77,78,82,79,78,79,79,78,76];
if(fixture(w).join()!=="708979988395706,1")throw Error("fixture");
```
