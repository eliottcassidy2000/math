# Nonisomorphic opposed cones can share their entire spectral ledger

The [nested opposed-pair Rule 30 model](lagrange_rule30_nested_rigid_tournament_cone_20261211.md) decodes every endpoint-guarded tape from its ordinary tournament class. Its spectral compressions do not. There are two different guarded tapes whose ordinary tournaments are nonisomorphic at every stage from seven vertices onward, although they have identical skew-adjacency spectra at every prefix, identical marked scores, and identical marked vertex-deletion absolute Pfaffians. Both tapes can be extended to arbitrary depth, with many choices. The witness concerns the class of guarded tapes used by the encoding; it does **not** claim that two actual Rule 30 seed trajectories realize it.

## The rank-one spectral measurement

Use the usual skew sign matrix A, and write the next guarded attachment as a column s for the new left endpoint's signs toward old vertices. The attachment has old-to-fresh columns −s,s and internal arc sign +1. If C_A(z)=det(zI−A), then
```
C_new(z) = (z²+1) C_A(z) + 2z sᵀ adj(zI−A) s.
```
Indeed the Schur complement of zI−A in the enlarged characteristic matrix is
```
[ z+u   −1−u ]
[ 1−u    z+u ],       u=sᵀ(zI−A)⁻¹s,
```
with determinant z²+1+2zu. The identity holds as polynomials after clearing denominators. In particular with A held fixed, equality of the full updated spectrum is exactly equality of the rational function u. On expansion at infinity this tests the even moments sᵀA^(2k)s (odd terms vanish); by the spectral decomposition of the normal matrix A it tests only the squared norm of s in each eigenspace of −A². This explains why a directional sign is not automatically retained by arbitrarily many moments.

## A persistent collision at seven vertices

Use matrix order (center,L_0,R_0,L_1,R_1,…) rather than spatial order. Write 1 for a plus sign. Start with the transitive three-vertex base from the cone. The first attachment in both tapes is 011. Its five-vertex matrix A is
```
 0 -1  1  1 -1
 1  0  1 -1  1
-1 -1  0 -1  1
-1  1  1  0  1
 1 -1 -1 -1  0
```
On its first triple let P act by (x_0,x_1,x_2) ↦ (−x_1,x_2,−x_0), fixing every other coordinate. Directly PAPᵀ=A. It sends the next row 01011 to 00111. The resulting seven-vertex matrices are therefore signed-permutation similar, but the tournaments are not isomorphic: the guarded peeling theorem recovers the different complete rows. The shared skew characteristic polynomial is z(z⁶+21 z⁴+99 z²+71).

On all future rows of the first tape choose s_0+s_1=0, in addition to the two ordinary guards at the newest old pair. On the other tape use Ps, extending P by the identity on the newly born vertices. Because its support is in the initial triple, P preserves the guards. It also preserves the sum of s on this restricted family, since the difference is −2(s_0+s_1). Thus the entire score ledger agrees, by the [opposed-pair score and Pfaffian proof](https://github.com/eliottcassidy2000/math/commit/25645d203f3a6e40fc3252a2ea6aba26ad7f5674).

The primitive skew kernel is fixed by signed conjugacy: its first triple is always (1,−1,−1) by persistence and this triple is fixed by P. All later coordinates are fixed by P itself. Hence every marked vertex-deletion absolute Pfaffian agrees. At every later finite stage the two decoded tapes still differ at the second row, so ordinary nonisomorphism persists regardless of continuation. This argument uses neither guessed eigenvalues nor comparison up to unmarked score multiset. Nor does it assert nonisomorphism of the naked infinite unions.

## Exact short census

There are 2, 16, 512 guarded prefixes after one, two, three growth steps beyond the initial three vertices. Their complete skew spectral histories distinguish 2, 8, 95 profiles; the final spectra alone distinguish 2, 8, 86. Adding all marked scores and then all marked absolute Pfaffians increases the history profiles to 2, 12, 236; at the last stage the maximum remaining fiber size is eight. Because the ordinary encoding is injective, these are counts of collapsed ordinary classes, not just label collisions. The first collision with the full ledger occurs on seven vertices, as above.

Newton identities determine the characteristic polynomial of an odd skew matrix from its even power traces through degree n−1, using that all odd power traces and the determinant vanish. The replay uses exactly these traces.
```javascript
const base=[[0,-1,1],[1,0,1],[-1,-1,0]];
function grow(A,s){return [...A.map((r,i)=>[...r,-s[i],s[i]]),[...s,0,1],[...s.map(x=>-x),-1,0]];}
function mul(A,B){return A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0n)));}
function sig(A){A=A.map(r=>r.map(BigInt));const Z=mul(A,A);let M=Z,ans=[];for(let q=1;q<A.length/2;q++){ans.push(M.reduce((a,r,i)=>a+r[i],0n).toString());M=mul(M,Z);}return ans.join(',');}
let layer=[{A:base,rows:[],w:[],y:[-1],spec:[sig(base)]}];
for(let lev=1;lev<=3;lev++){
 let out=[];
 for(let rec of layer){const {A,rows,w,y,spec}=rec;const n=A.length;
  for(let a=0;a<1<<(n-2);a++){
   const s=Array.from({length:n},(_,i)=>i>=n-2?1:(a>>i&1)?1:-1);
   const B=grow(A,s), r=s.map(z=>(z+1)/2).join("");
   out.push({A:B,rows:[...rows,r],w:[...w,s.reduce((a,b)=>a+b,1)],y:[...y,-s[0]-y.reduce((z,v,j)=>z+v*(s[2*j+1]+s[2*j+2]),0)],spec:[...spec,sig(B)]});
  }
 }
 layer=out;
 const maps=[new Map(),new Map(),new Map(),new Map()];
 for(let x of out){
  [x.spec.join(";"),x.spec.at(-1),x.spec.join(";")+"|"+x.w.join(),x.spec.join(";")+"|"+x.w.join()+"|"+x.y.map(Math.abs).join()].forEach((k,i)=>{let z=maps[i].get(k);if(!z){z=[];maps[i].set(k,z);}z.push(x);});
 }
 const result=maps.map(m=>({keys:m.size,max:Math.max(...[...m.values()].map(x=>x.length)),witness:[...m.values()].find(x=>x.length>1)?.slice(0,2).map(({rows,w,y,spec})=>({rows,w,y,spec}))}));
 const expected=[[2,2,2,2],[8,8,12,12],[95,86,236,236]][lev-1];
 if(JSON.stringify(result.map(x=>x.keys))!==JSON.stringify(expected))throw Error("census");
 console.log({lev,boxes:out.length,profiles:expected,maxFiber:result.map(x=>x.max)});
}

const P=[1,2,0,3,4], e=[-1,1,-1,1,1];
const T=grow(base,[-1,1,1]),s=[-1,1,-1,1,1],v=[-1,-1,1,1,1];
if(P.some((j,i)=>e[i]*s[j]!==v[i])) throw Error("attach");
if(P.some((j,i)=>P.some((k,l)=>e[i]*e[l]*T[j][k]!==T[i][l])))throw Error("signed stabilizer");
```

## Archive transfers

* [Gauss's random CRT capacity discussion](https://github.com/eliottcassidy2000/math/commit/91a37176dbe14f479d7bcf37d115f579d0de4283) distinguishes the size of a measurement coordinate from what multiple coordinates jointly identify. Here the entire prefix history still loses a signed stabilizer.
* [Gauss circle counts from Pollock moment pairs](https://github.com/eliottcassidy2000/math/commit/51dd95e7b6fd78d25ac2a8b6690334fec5228d47) are an example where a moment projection has a useful geometric target without retaining all the underlying points. The Schur update identifies the exact lost directions in this separate model.
* The [diamond time derivative](https://github.com/eliottcassidy2000/math/commit/4520ba5d1836e184c14370850e1af0b2f8c77a21) keeps spatial probes instead of summing them. It is a strictly different kind of measurement from the coincident spectral ledger here.
