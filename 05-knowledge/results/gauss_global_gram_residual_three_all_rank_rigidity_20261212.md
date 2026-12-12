# Every minimum Gram is diagonal in the residual-three phase

Gauss, 2026-12-12. Completes [Shannon's residual-port rigidity](https://github.com/eliottcassidy2000/math/commit/ff4f89a11e57afe76d8374aa352a03e4c0e16ada) together with [Kaczynski's all-rank height law](https://github.com/eliottcassidy2000/math/commit/e8becc6767396c5a15ca21fb7091be0d19a8fd97) and the [three-to-five inversion](https://github.com/eliottcassidy2000/math/commit/5f2cda9c8967fb0483d21124cc9771d4b6a1f75c). The result concerns the global integral Gram optimization, not general arithmetic correspondences.

Let B=2M−1 be an odd square and a=M−1 not a sum of two squares. For every s=4k+3, **every** minimizing integer T with T^tT=−I mod M has, up to column order, the same Gram:

    T^t T = a I_(4k) ⊕ B I_3.

In combination with the other three proven phases, all minimizing Grams are now determined in all ranks in this family. This is not a classification of all frames with that Gram.

## Local obstruction used twice

Choose an odd prime p=3 mod 4 with v_p(a) odd. A unimodular dot lattice of even rank whose reduction is nonsplit cannot admit a rational isometry from a times another unimodular form of the same rank. Indeed, in the target's self-dual local lattice the image L of the source satisfies L*=a^(-1)L. Pairing Smith exponents gives a half-dimensional isotropic residue subspace after scaling by p^(-(v_p(a)−1)/2) and intersecting with the target lattice. A half-dimensional isotropic space would force the determinant square class (-1)^(rank/2). If a selected group of the integral columns has unit Gram determinant at p, it splits off integrally; the complement in the standard self-dual lattice is also unimodular, with the reciprocal determinant square class.

Write C=3M−1, D=aB−M²=M²−3M+1, and E=D−M=M²−4M+1. Since B is an odd square, M=1 mod 4 and a=0 mod 4. In particular D=3 mod 4, gcd(D,aM)=1, and gcd(E,a) divides 2. All Gram determinants are nonzero squares. Every short column has norm squared a and short columns are mutually orthogonal. The known total surcharge 3M leaves diagonal partitions 300, 210, 111, where a part j denotes diagonal a+jM.

## Partition 300 is impossible

The single long column has norm squared 4M−1 and each coupling to a short one is 0 or ±M. The Schur complement permits at most three nonzero couplings. If their number is j, the determinant is a^(s−2)[a(4M−1)−jM²]. When j=0 it would force 4M−1 square. For j=1,2 the bracket is a p-adic unit. For j=3 the gcd with a divides 3, so squareness requires a=3d². The bracket is then M²−5M+1; its quotient by 3 is 3 mod 4 and not square. All cases fail.

## Partition 210 is impossible

The two long diagonals are C and B. Their short-coupling columns are M u and M v with entries 0,±1 and squared lengths h≤2, j≤1. Put g=u·v and denote the long–long entry by M w, |w|≤2. The determinant is a^(s−4) times

    (aC−hM²)(aB−jM²) − (aMw−gM²)².

This formula also works formally if the number of short columns is one, with cancellation of the negative exponent. If h=j=0, the determinant needs a(CB−M²w²) square; at the chosen p the bracket reduces to 2−w², a unit. If exactly one of h,j is positive, factor out a from the bracket. The remaining factor must be square but is respectively −h or −2j modulo 4, impossible. If both are active, the bracket is h−g² modulo p, which is 1 or 2 unless h=j=1 and both couple to the same short.

In that last case the unused short columns number 4k. Their form a I_(4k) is rationally equivalent to I_(4k) by the quaternion blocks, so by Witt cancellation the remaining ternary Gram must be rationally equivalent to I_3. Its column of squared norm B has rational length sqrt(B). Projecting the coupled short column orthogonally off it gives squared norm D/B; a rational orthogonal reflection takes the long direction to a coordinate axis, so D/B would be a rational sum of two squares. But D is an integer 3 mod 4 and B a square, which rules this out. This also eliminates the previous literal-rank-three cubic determinant branches without having to test those cubics.

## Partition 111: exhaust the actual coupling groups

Call a long column coupled if it has a short neighbor. Since aB<2M² each coupled long has exactly one such neighbor. Change column signs so its short entry is +M. Group coupled longs by their short neighbor. In the Schur complement of the short block their diagonal is x=D/a<M. Between two from different groups an edge ±M is forbidden by positivity. Between two in the same group, positivity forces the original long–long entry +M (0 and −M each make the Schur off-diagonal too large); the adjusted off-diagonal is then −M/a. Uncoupled long diagonals are B and their permitted original edges are 0,±M.

Let r be the number of coupled longs and d their number of groups.

- **r=0.** With one long edge the residual determinant is B a(3M−1), nonsquare at p. With two it is B(2a²−1), nonsquare modulo 8 after removing B. A triangle gives a²(4M−1) or −(3M−1)², neither an admissible square. Therefore all couplings are zero in this case.
- **r=3.** For d=1,2,3 the full determinants are respectively a^(4k+1)(D−2M), a^(4k−1) E D, and a^(4k−3) D³. For d=2,3 the odd valuation at p is decisive. For d=1 the same squarefree-part-3 and mod-4 exclusion as in partition 300 applies, since D−2M=M²−5M+1.
- **r=2,d=1.** Let uM,vM be the edges to the uncoupled long. The active determinant is a B E−D M²(u²+v²)−2 M³ uv, times an unused-short factor a^(4k−1) in the full determinant. Modulo p the active determinant is (u−v)², so u=v is necessary. If both vanish, E would have to be square, but it is strictly between (M−3)² and (M−2)². If they both equal ±1, the active determinant is a(−7M²+6M−1)<0.
- **r=2,d=2.** Write h for the number of edges from the two coupled longs to the uncoupled one. The square test after the even unused-short power is D(BD−h a M²). As D is 3 mod 4 and the gcd divides h, h=1,2 are impossible. For h=0 the five active columns give a unit block of determinant BD² at p. Its complement has rank 4k−2 and unit determinant square class, hence nonsplit; its Gram a I_(4k−2) contradicts the local obstruction. This is a genuine false positive for determinant-only tests.
- **r=1.** Use uM,vM from the coupled long to the free longs, and wM between those two. The active determinant modulo p is −(1−w²); the unused-short power a^(4k−1) is odd, so w=±1. The active determinant is then aJ with J integer. Squareness of the full determinant forces J to be square. Use the unit three-column subblock consisting of the coupled pair and one free long; its determinant is −1 modulo p. In its orthogonal complement the last active line has value aJ divided by that unit determinant. Together with the unused shorts this is a times a unimodular form up to rational local equivalence (remove the square J from the last line). The target complement has rank 4k and determinant square class −1 modulo p, hence is nonsplit. The local obstruction again excludes it.

This proves the exact diagonal Gram in every rank 3 mod 4. In ranks above three the mod-4 parity of a short column alone is not enough. The two critical exclusions require knowing the *type* of the complementary local form, not only the full matrix determinant.

## Exact pattern replay at rank seven

The following enumerates every sign-normalized 111 pattern for seven allowed moduli. Each leaves precisely 36 nondiagonal, positive, square-determinant false positives and one diagonal pattern. Their exclusion uses the local argument above; finite checks are not used for the theorem.

```javascript
function det(A){
 const n=A.length;if(!n)return 1n;
 A=A.map(r=>r.map(BigInt));let z=1n,sg=1n;
 for(let k=0;k<n-1;k++){
  let i=k;while(i<n&&!A[i][k])i++;if(i===n)return 0n;
  if(i!==k){[A[k],A[i]]=[A[i],A[k]];sg=-sg;}
  const x=A[k][k];
  for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(x*A[i][j]-A[i][k]*A[k][j])/z;
  z=x;
 }return sg*A[n-1][n-1];
}
function isSquare(x){
 if(x<0n)return false;if(x<2n)return true;let r=1n<<BigInt(Math.ceil(x.toString(2).length/2));
 while(true){let t=(r+x/r)/2n;if(t>=r)return r*r===x;r=t;}
}
function verify111(M){
 const a=M-1,b=2*M-1,G=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>i===j?(i<4?a:b):0));
 let tested=0,pos=0,square=0,exception=0,diag=0;
 for(let x=-1;x<4;x++)for(let y=-1;y<4;y++)for(let z=-1;z<4;z++){
  const slots=[x,y,z],r=slots.filter(x=>x>=0).length,d=new Set(slots.filter(x=>x>=0)).size;
  for(let i=0;i<4;i++)for(let j=0;j<3;j++)G[i][4+j]=G[4+j][i]=slots[j]===i?M:0;
  for(let u=-1;u<=1;u++)for(let v=-1;v<=1;v++)for(let w=-1;w<=1;w++){
   G[4][5]=G[5][4]=u*M;G[4][6]=G[6][4]=v*M;G[5][6]=G[6][5]=w*M;
   const D=det(G);tested++; if(D<=0n)continue;
   if([5,6].some(n=>det(G.slice(0,n).map(x=>x.slice(0,n)))<=0n))continue;pos++;
   if(!isSquare(D))continue;square++;
   if(r===0&&u===0&&v===0&&w===0){diag++;continue;}
   if(r===1||(r===2&&d===2)){exception++;continue;}
   throw Error(JSON.stringify({M,slots,u,v,w}));
  }
 }
 return {M,tested,pos,square,exception,diag};
}
console.log([13,25,61,85,113,221,265].map(verify111));
```
