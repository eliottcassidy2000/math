# Full Laplacian blocks of the subdouble retirement boards

The [radial spectral gap calculation](gauss-erdos600-retirement-gluing-spectral-gap.md) uses the first positive mode of two punctured cubes glued along matched singleton sites. [The exact-double spectral ordering](shannon-erdos600-exact-double-laplacian-dominance.md) asks for more than a gap. Here is an exact all-spectrum reduction for every subdouble layer. In particular, at paired active dimensions j and j+1, all representation blocks of index r≥2 match after equal-size binary padding; a comparison can be restricted to only O(j) exceptional eigenvalues if one uses the common S_j symmetries and splits the last coordinate. I give an explicit all-spectrum formula and a numerical ordering check, not a proof of the ordering for all j.

## Exact blocks

Use active dimension a, and reflection sign ε=0 or 1 (even or odd under shore swap). For r=0,...,floor(a/2), write
```
m(a,r)=binom(a,r)−binom(a,r−1),    binom(a,−1)=0.
```
Each block occurs m(a,r) times in the given reflection sector. Its level labels are r,...,a−r, with level 0 omitted except in the union's even sector. The squared off-diagonal between adjacent levels k and k+1 is
```
(k+1−r)(a−k−r),
```
except that the origin edge in the union's even sector has squared coefficient 2a. The diagonal equals a except:
- at level zero in the union's even sector it is 2a;
- at level one it is a+2ε for union, and a−1+2ε for XOR.

To prove the block formula, use the orthogonal Boolean-lattice chains. Let U add one element of a subset and D=U* remove one, acting on indicator vectors by incidence. The elementary cancellation of off-diagonal moves gives [D,U]=(a−2k)I on level k. A vector v in ker(D) at level r generates its chain v,Uv,... with
```
D U^j v = j(a−2r−j+1) U^(j−1)v.
```
This follows by summing the commutators at levels r through r+j−1. It gives the squared normalized raising coefficient above and termination at a−r. The raising operator is injective before the middle: ||Uw||²=||Dw||²+(a−2k)||w||² at level k<a/2. The kernel dimensions at the lower origins are therefore m(a,r). Chains from distinct origins are orthogonal by adjunction, and the sum of their multiplicities on level k is binom(a,k) (telescope over r≤min(k,a−k)), giving all coordinates. The usual cube graph has adjacency U+D. Reflection and deleting or restoring the central vertex alter only the singleton diagonal and origin edge, as in the radial argument. This proves the formula without diagonalizing exponentially large matrices.

In particular the r≥2 blocks never see the seam and have the ordinary cube eigenvalues 2r,2r+2,...,2(a−r) (equivalently the centered spin ladder above, or conjugation by a 45-degree rotation in the symmetric tensor model of chain length a−2r). The whole boundary perturbation is supported on r=0 and r=1 in the full S_a action. When comparing the union in a=j padded once by a binary axis to the XOR in a=j+1, use permutations of the shared j axes instead. For any r≥2 no chain visits base layers 0 or 1, hence no seam or origin modification is seen in either graph; the two identical copies of the j-cube on those chains are each padded by the last binary coordinate. For r=1 the two types also satisfy pointwise spectral dominance in this common subspace: identify the two base shores and the extra binary coordinate, use zero at all base-empty vertices, and compare energies. Both retain the same internal cube edges. The union adds the origin edge contribution at base level one in layer 0 and matching edges in layer 1; any origin edge or matching contribution of the XOR graph is already present in the union. Thus the union operator minus XOR is positive semidefinite on r=1. The only unresolved comparison block is r=0 for the shared S_j: it has dimension 4j+2.

## Numerical test of the residual ordering

The full pointwise sorted union-over-XOR ordering holds numerically for active union dimensions 1 through 12, including the degenerate first layer where the union is a triangle. At equal size the relevant comparison is union(a) Cartesian product K₂ versus XOR(a+1); any common further padding preserves an established sorted eigenvalue inequality. This test groups at integer eigenvalues numerically, so it is evidence rather than an exact root-isolation certificate. The exact block laws and the r≥1 comparisons above do not depend on it.

```js
console.log((function(){
const bin=(n,k)=>{if(k<0||k>n)return 0;let u=1;for(let i=1;i<=k;i++)u=u*(n+1-i)/i;return Math.round(u);};
function eig(di,off){let R=[];for(let k=1;k<=di.length;k++){let a=-1,b=100;for(let i=0;i<65;i++){let m=(a+b)/2,v=di[0]-m,n=0;for(let j=0;j<di.length;j++){if(Math.abs(v)<1e-14)v=-1e-14;n+=+(v<0);if(j+1<di.length)v=di[j+1]-m-off[j]/v;}if(n>=k)b=m;else a=m;}R.push((a+b)/2);}return R;}
function spec(a,U){let f=[];for(let k=0;k<=a/2;k++)for(let side=0;side<2;side++){let D=[],O=[];const start=k||(U&&!side?0:1);for(let j=start;j<=a-k;j++){D.push(j===0?2*a:j===1?a+(U?2*side:2*side-1):a);if(j<a-k)O.push((j+1-k)*(a-j-k)*(j===0?2:1));}let e=eig(D,O);for(let i=0;i<bin(a,k)-bin(a,k-1);i++)f.push(...e);}
return f.sort((a,b)=>a-b);}
return Array.from({length:12},(_,i)=>i+1).map(a=>{const S=spec(a,true).flatMap(x=>[x,x+2]).sort((a,b)=>a-b),T=spec(a+1,false),F=S.map((x,i)=>x-T[i]);return [a,F.findIndex(x=>x< -1e-7),Math.min(...F),F.filter(x=>x< -1e-7).length,S.length]});
})());
```

The [named seam spanning-tree law](erdos600-retirement-tree-three-carrier-seam-law.md) probes the same carriers through a determinant after electrical elimination. Here the unreduced Laplacian keeps the internal modes too, with all high-index modes cancelling in the paired comparison. The [Petersen slab profiles](gauss-petersen-slab-two-lies-and-full-fixed-profile.md) and [Frobenius coset orbitals](gauss-frobenius-tower-coset-action-block-chain.md) provide two other examples where pinning the correct small symmetry sector separates the hard observable from an exact background. This remains the ternary sparse host.
