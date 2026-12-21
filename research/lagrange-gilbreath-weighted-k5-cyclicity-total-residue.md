# Weighted K5: exact cyclicity density and the total-weight bias

The [weighted tetrahedron calculation](https://github.com/eliottcassidy2000/math/blob/08993ef62ef279110ce5000bacd526e519dd20b5/research/gauss-gilbreath-tetrahedral-cyclicity-density-and-mod3-hosts.md) finds a residue distinction only at 2. In the complete five-label model it persists at *every* prime, but its size does not depend on the type of the associated quadric.

For each prime p, the number of edge vectors mod p with specified total s and cyclic local cokernel is
```
s!=0: p^9−p^6−p^4,
s=0 : p^9−p^6−p^4+p^2.
```
The denominator is p^9 per slice. Thus the unconditioned positive-weight box density is 1/(zeta(3) zeta(5)); for any fixed total congruence conditions at finitely many primes replace only the corresponding local factors. This is a complete-label-graph computation, not a claim that K5 is an admissible physical cotree host.

## Kernel inversion

Ground one vertex. The edge variables identify the entire space of symmetric 4-by-4 matrices A. Total weight is ell(A)=trace(A)+sum_{i<j} A_ij, and the gate is rank at least three. For a subspace U required to lie in the kernel, let W=U^perp, with dim W=4−dim U. The matrices with this kernel condition are the symmetric matrices supported on W, of dimension dim W(dim W+1)/2. On this space ell is identically zero exactly when the quadratic form
```
Q(x)=sum_i x_i^2+sum_{i<j} x_i x_j
```
vanishes identically on W. This uses that the symmetric matrices supported on W are spanned by rank-one vv^T, in characteristic two as well: using pairs of vectors and subtracting their individual squares obtains each off-diagonal generator. In the nonvanishing case each total-weight slice gets the same count.

If kernel nullity is k, the indicator of k<=1 is a linear combination of the counts of u-dimensional subspaces of the kernel, with coefficients
```
a_0=1, a_1=0, a_2=−1, a_3=p(p+1), a_4=−p^3(p^2+p+1).
```
These follow by evaluating at k=0,...,4 and triangular subtraction of the Gaussian binomial counts. Consequently the excess pass count at s=0 over any s!=0 is
```
−p^3 I_2 + p^2(p+1) I_1 − p^3(p^2+p+1),
```
where I_j counts j-dimensional totally singular subspaces of Q.

For p odd and different from 5 the form has rank four: its matrix is (I+J)/2. Split off a hyperbolic plane; existence follows from isotropy of a nondegenerate ternary subform, by intersecting two sets of more than p/2 square values after diagonalization. The remaining binary form is either split or anisotropic. Counting the values of xy against that form gives I_1=(p+1)^2 or p^2+1, respectively. In the split case each isotropic line lies in two totally singular planes, since its perpendicular quotient is a split binary space; in the nonsplit case none does. Thus I_2=2(p+1) or 0. At p=5 there is a one-dimensional radical; the rank-three quotient has p+1 rational isotropic lines, so I_1=p(p+1)+1 and I_2=p+1, with every plane containing the radical. At p=2 the five nonzero singular vectors are the four weight-three vectors and the all-ones vector; any two sum to a nonsingular vector, so I_1=5 and I_2=0. In all cases substitution gives excess p^2.

## Unconditioned counts and the product

The failing ranks 0 and 1 account for p^4 matrices together. Rank 2 accounts for [4 choose 2]_p p^2(p−1), by choosing the kernel and any invertible symmetric form of size two. Thus the failing total is p^7+p^5−p^2 out of p^10. Combining this with the excess p^2 gives the displayed slice counts and the unconditional factor (1−p^−3)(1−p^−5). The rank-at-most-two locus has codimension three in symmetric size four. The [weighted-core geometric sieve](https://github.com/eliottcassidy2000/math/blob/f4da8612a9ec1e1417050d1e00813038fcc2242b/research/weil-gilbreath-cyclic-leading-optima-rank-one-weighted-cores.md) therefore makes the large-prime tail vanish in a full-dimensional dilated box, and CRT gives the product. Fixed congruence conditions still have positive box density, so the tail argument also applies to them. No uniform growing-total slicing or prime-tape assertion is made.

## Direct finite replay

```js
function census(p){
 const S=Array.from({length:4},()=>Array(4).fill(0)),E=[];
 for(let i=0;i<4;i++)for(let j=i;j<4;j++)E.push([i,j]);
 const count=Array(p).fill(0);
 function rank(A){let r=0;for(let j=0;j<4;j++){
  let i=r;while(i<4&&!A[i][j])i++;if(i===4)continue;[A[r],A[i]]=[A[i],A[r]];let u=1;while(u*A[r][j]%p!==1)u++;
  for(let k=r+1;k<4;k++){let q=A[k][j]*u%p;for(let h=j;h<4;h++)A[k][h]=(A[k][h]-q*A[r][h]+p*p)%p;}r++;
 }return r;}
 function go(j,s){if(j===E.length){if(rank(S.map(r=>r.slice()))>=3)count[s]++;return;}
  let [a,b]=E[j];for(let k=0;k<p;k++){S[a][b]=S[b][a]=k;go(j+1,(s+k)%p);}}
 go(0,0);return count;
}
for(let p of [2,3]){let A=census(p),base=p**9-p**6-p**4;
 if(A.some((x,i)=>x!==base+(i===0?p**2:0)))throw Error(A);console.log(p,A);
}
```
