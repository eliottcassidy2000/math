# Sharp linear root precision for equal-scale interpolation charts

This improves the [exterior-power bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8277fa457580e2813bb1f8c261412165dfb5c419/notes/equal-scale-smith-address-precision-sharp-cubic.md). Suppose all named pairwise differences of two charts of sizes r,s have valuation k, in a DVR with uniformizer π. Then **min(r,s)k address digits suffice**, for any named root perturbation maintaining this board. This replaces a quadratic degree bound on equal-size charts by a sharp linear one. It concerns the *Smith type*, not finding a lift for a prescribed pair of reports or constructing the global shtuka.

Translate by a common address, then normalize the roots by π^k. Work modulo the polynomial of the r-site chart in the variable U=T/π^k. Write A for multiplication by the normalized polynomial of the other chart on the power basis in U. The residue charts are disjoint, so A is integral and invertible. If M is multiplication by the original polynomial on the basis in T, then
```
D = diag(1,π^k,…,π^((r−1)k));     M = π^(sk) D^−1 A D.
```
For root precision N≥k the perturbation gives A'≡A mod π^(N−k), even if the first chart's polynomial also changes: monic remainder reduction uses only additions and multiplications of the normalized coefficients. Consequently
```
M^−1 M' = D^−1 (A^−1 A') D
```
is integral for N−k≥(r−1)k, since conjugation can lose at most (r−1)k digits. Its determinant is a unit, so this is a change of column basis over the DVR. This gives rk; exchanging the two charts gives sk, as both cokernels present the same quotient by the two polynomials. For N=k, the claim uses the standing hypothesis that both boards retain equal valuation k, so normalized A' still has unit determinant.

## Sharpness at equal degree

Take r=s, rk−1>k, and any p≡1 mod r with at least two distinct nonzero r-th powers modulo p. Choose normalized polynomials U^r−a and U^r−b with a,b Teichmüller units lifting two such powers. Both split with simple, disjoint residues over ℤ_p. Scale every marked root by p^k. Initially M is the scalar p^(rk)(a−b) and the Smith exponents are all rk.

Move just one original root of the second chart by p^(rk−1). The change in its polynomial is exactly minus that displacement times the monic degree r−1 product of the other roots. Hence the lower-left entry of M changes by an element of valuation rk−1 and the Smith type changes, while the 2r roots still agree through rk−1 digits and all pairwise valuations remain k. In fact exactly one exponent becomes rk−1: modulo p the matrix divided by p^(rk−1) is a unit times multiplication by T^(r−1) modulo T^r, of rank one. The largest exponent is at most rk+1: the normalized inverse A'^−1 is scalar modulo p^(rk−1−k), so D^−1 A'^−1 D has no entry with valuation below −1. The determinant valuation stays r²k, forcing exactly one rk+1 and all other exponents rk. This works in particular in degree four at p=17, with no formal or asymptotic precision gap.

```js
const p=17n,A=[17n,467381n,952476n,1419840n],B=[51n,17714n,1402143n,1419806n];
function poly(L){let f=[1n];for(const a of L){let g=Array(f.length+1).fill(0n);for(let i=0;i<f.length;i++){g[i]-=a*f[i];g[i+1]+=f[i];}f=g;}return f;}
function matrix(A,B){const P=poly(A),Q=poly(B),n=A.length;return Array.from({length:n},(_,j)=>{let f=[...Array(j).fill(0n),...Q];for(let i=f.length-1;i>=n;i--){let t=f[i];for(let k=0;k<=n;k++)f[i-n+k]-=t*P[k];}return f.slice(0,n);});}
function det(M){if(!M.length)return 1n;return M[0].reduce((s,x,i)=>s+(i%2?-1n:1n)*x*det(M.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n);}
function val(x){if(!x)return Infinity;let k=0;while(x%p===0n){x/=p;k++;}return k;}
function smith(A,B){let M=matrix(A,B),prev=0,s=[];for(let k=1;k<=4;k++){let C=[];for(let z=1;z<16;z++){let L=[0,1,2,3].filter(i=>z>>i&1);if(L.length===k)C.push(L);}let v=Math.min(...C.flatMap(I=>C.map(J=>val(det(I.map(i=>J.map(j=>M[i][j])))))));s.push(v-prev);prev=v;}return s;}
const C=[B[0]+p**3n,...B.slice(1)];
for(const X of [B,C]){const L=A.concat(X);if(L.some((x,i)=>L.slice(i+1).some(y=>val(x-y)!==1)))throw Error("valuation");}
if(String(smith(A,B))!=="4,4,4,4"||String(smith(A,C))!=="3,4,4,5")throw Error("smith");
```
