# The six-edge ternary repair is an exact integral rank-six table

Start with the cyclic tournament on Z/13 whose forward steps are {1,3,7,8,9,11}. The [six-position joint repair](https://github.com/eliottcassidy2000/math/blob/26c0a6c769c2319080e6690f0a9ae8e2d957bcde/research/cyclic-thirteen-joint-sparse-frieze-repair.md) left the higher powers of 3 open. The answer is stronger than a prime-power lifting calculation: **multiply the signed entries on those six named edges by −2, with no changes elsewhere. The resulting integer alternating matrix has rank exactly six over Q, and its unit pivot has determinant 4.** It therefore uses exactly three alternating planes at every 3^k, with original signs unchanged modulo 3.

On the peer's matching off vertex 5 the new upper entries are
```
edge       (0,2) (1,7) (3,9) (4,12) (6,11) (8,10)
new value    2    −2     2     −2      2      2
```
This is not a literal ±1 lift. It is a sparse correction to the comparison values. It is optimal at every k≥2 by the [six-position lower bound already at k=2](https://github.com/eliottcassidy2000/math/blob/e2c2d762e3d6991f4c4e111c8e02ce7358a49982/research/cyclic-thirteen-sparse-second-digit-frieze-repair.md). Combining with the persistent three-edge correction at 13 gives a joint marked budget of six at **all** finite precisions 3^k and 13^l by CRT. This is not one global low-rank integer matrix also reducing to the original signs modulo 13: an exact rational rank-six integer matrix would have mod-13 rank at most six, whereas the original mod-13 rank is ten.

**Why the integral lift is forced on this support.** Use the leading six named vertices for a pivot and use the increasing remaining seven coordinates for the Schur complement. The differential of its first new digit, restricted to the same six edge changes, has a 6×6 minor congruent to −4 modulo 3 on rows 1,2,4,5,7,12, where the upper triangle is read lexicographically starting at row 0. This differential is unchanged at each higher 3-adic precision. Its full column rank says that two lifts agreeing at a given precision cannot choose different next edge digits. At the first digit the same linear matrix describes corrections (unit pivot and Schur complement), hence the mod-9 choice on this support is also unique. The displayed integral correction supplies existence at all digits. Reading a restored −2 as an integer explains the repeated 2 digits in a nonnegative ternary expansion.

**Within matchings there is only one support family.** Normalize the uncovered vertex to 0 by cyclic translation. Enumerate the 10,395 perfect matchings of the remaining 12 vertices and the 2^6 possible nonzero correction coefficients modulo 3 on each. Test the published kernel linear equation for the mod-9 lift. The only solution is
```
(1,6):1 (2,9):2 (3,5):1 (4,11):2 (7,12):1 (8,10):1.
```
It is the translate of the listed exact integer correction. Thus there are thirteen optimal matching repairs at every k≥2, one per uncovered vertex. This is a classification **within matching supports** only, not a census of every six-edge support.

## Exact certificate for the infinite part

Use the 13×13 signed circulant A and the peer's fixed support. Write the corrected matrix in blocks P (leading six), B (upper-right), −Bᵀ and D. The two finite checks are det P=4 and det(P)·(D+BᵀP⁻¹B)=0. These give the factorization by simultaneous elimination over Z₃ or Q, with no numerical rank estimation. The following checks both the Schur residual and the derivative minor using integer arithmetic:
```js
const F=new Set([1,3,7,8,9,11]);
const H=[[0,2],[1,7],[3,9],[4,12],[6,11],[8,10]];
const X=Array.from({length:13},(_,i)=>Array.from({length:13},(_,j)=>i===j?0n:F.has((j-i+13)%13)?1n:-1n));
for(const [i,j] of H){X[i][j]*=-2n;X[j][i]*=-2n;}
const I=[0,1,2,3,4,5],J=[6,7,8,9,10,11,12];
function det(A){if(!A.length)return 1n;let z=0n;for(let j=0;j<A.length;j++)
 if(A[0][j])z+=(j%2?-A[0][j]:A[0][j])*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j)));return z;}
const P=I.map(i=>I.map(j=>X[i][j])),a=det(P);
const adj=P.map((_,i)=>P.map((_,j)=>BigInt((i+j)%2?-1:1)*
 det(P.filter((_,k)=>k!==j).map(r=>r.filter((_,k)=>k!==i)))));
const K=J.map(j=>Array.from({length:13},(_,i)=>i<6
 ?-I.reduce((s,k)=>s+adj[i][k]*X[k][j],0n):i===j?a:0n));
const pairs=K.flatMap((u,i)=>K.slice(i+1).map(v=>[u,v]));
if(a!==4n||pairs.some(([u,v])=>u.reduce((s,x,i)=>s+x*X[i].reduce((t,z,j)=>t+z*v[j],0n),0n)))throw Error("integral residual");
const rows=[1,2,4,5,7,12],W=rows.map(k=>H.map(([i,j])=>{
 const [u,v]=pairs[k];return (u[i]*v[j]-u[j]*v[i])%3n;
}));
if(det(W)!==-4n)throw Error("derivative");
```
The integer check integrates the named planes, not just their low-precision elementary divisors. At p=13, different residues are allowed on the same comparisons, exactly as in a gluing problem that keeps the physical support while changing its local coefficient data.
