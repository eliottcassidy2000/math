# The exact budget for three Frobenius-invariant Golay banks

2026-12-12. [Euler's mixed 34-cell result](https://github.com/eliottcassidy2000/math/commit/aa43bb1c3b638790734ea40862ad98c687bc8fdb) shows that mixing two natural cuts can cover every nonzero syndrome in three products when neither cut alone can. Here the banks may be *any* Frobenius-invariant subsets of the fixed decoded-centroid-zero cell. This gives exact optimization certificates in that finite model, not a claim about unrestricted subsets.

## Three optimization answers

* **One bank reused three times:** minimum bank size **44**; exactly 54 choices attain it. Two factors cannot suffice even with the full 89-cell, whose two-fold product covers only 1,706 of 2,047.
* **Three separately chosen banks, minimum total size:** **58**, with sizes 12,23,23. Exactly two unordered bank triples attain this.
* **Three separately chosen banks, minimum largest size:** **22**, necessarily with all three of size 22. There are 340 unordered minimax triples. A cap smaller than 22 leaves at most 12 elements per bank, giving at most 1,728 ordered products.

Use the field F₂[β] with β of order 23 and minimal polynomial z^11+z^9+z^7+z^6+z^5+z+1. In exponent addresses for the primitive generator α=1+β, the centroid-zero cell is the union of the doubling orbits with least representatives
```
0, 21, 39, 95, 159, 205, 381, 703, 887     (mod 2047).
```
The first orbit is the singleton; all others have length 11. The two total-budget winners have representative banks
```
{0,95}, {0,21,159}, {0,205,381}
{0,95}, {0,21,159}, {0,381,887}.
```
Their weakest address has just one ordered witness, at respectively 353 and 275 addresses, so this saving trades away the redundancy of the larger natural banks. An example at the minimax budget is {21,39}, {21,95}, {205,381}.

## Exhaustive certificate

The replay reconstructs the actual centroid-zero support from singletons, pairs, and triples in the Golay chart; then it logs each nonzero syndrome in base α and partitions it by doubling. Thus the invariant-bank universe is exactly the 511 nonempty orbit unions. Multiplication becomes addition in Z/2047, and the set sum is an OR of cyclic rotations of a 2,047-bit word. We enumerate bank triples up to permutation; only the product-cardinality bound |A||B||C|≥2047 is used to skip a candidate in the exact budget checks. Testing every triple of total size ≤58 proves both the threshold and the exact two optimizers; testing cap 22 together with the elementary cap-12 bound proves minimax. All coverage claims are exact bitset equalities.

```js
const M=2047,P=2048,G=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const mul=(a,b)=>{let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&P)a^=G;}return c};
let expo,ln,alpha;
for(alpha=2;alpha<P;alpha++){
 expo=[];ln=new Map();let z=1;while(!ln.has(z)){ln.set(z,expo.length);expo.push(z);z=mul(z,alpha)}
 if(expo.length===M)break;
}
const s=[1];for(let i=1;i<23;i++)s.push(mul(s.at(-1),2));
const F=[0];
for(let i=0;i<23;i++)for(let j=i+1;j<23;j++){
 if((i+j)%23===0)F.push(ln.get(s[i]^s[j]));
 for(let k=j+1;k<23;k++)if((i+j+k)%23===0)F.push(ln.get(s[i]^s[j]^s[k]));
}
const O=[],used=new Set,Fset=new Set(F);
for(const a of F.sort((a,b)=>a-b))if(!used.has(a)){
 let x=a,list=[];
 do{if(!Fset.has(x))throw Error("orbit");used.add(x);list.push(x);x=(2*x)%M;}while(x!==a);
 O.push(list);
}
const K=(1n<<2047n)-1n,rot=(w,k)=>((w<<BigInt(k))&K)|(w>>BigInt(2047-k));
const fuse=(w,x)=>{let z=0n;for(const a of x){z|=rot(w,a);if(z===K)break}return z;};
const sets=[];
for(let m=1;m<512;m++){
 const x=O.flatMap((o,j)=>(m>>j)&1?o:[]);
 sets.push({m,x,L:x.length,B:x.reduce((p,a)=>p|(1n<<BigInt(a)),0n)});
}
sets.sort((a,b)=>a.L-b.L||a.m-b.m);
const ones=w=>w.toString(2).replace(/0/g,"").length;
const ok=(p,m)=>{if(!p)throw Error(m)};
ok(alpha===3&&F.length===89&&O.map(o=>o[0]).join()==="0,21,39,95,159,205,381,703,887","chart");
ok(ones(fuse(sets.at(-1).B,F))===1706,"two-product bound");
const singles=sets.filter(S=>S.L<=44&&fuse(fuse(S.B,S.x),S.x)===K);
ok(singles.length===54&&singles.every(S=>S.L===44),"single-bank threshold");
function mixed(budget,cap){
 const Q=sets.filter(S=>S.L<=cap),ans=[];
 for(let i=0;i<Q.length;i++){
  const A=Q[i];if(3*A.L>budget)break;
  for(let j=i;j<Q.length;j++){
   const B=Q[j];if(A.L+2*B.L>budget)break;
   if(A.L*B.L*Math.min(cap,budget-A.L-B.L)<M)continue;
   const S=fuse(A.B,B.x);
   for(let k=j;k<Q.length;k++){
    const C=Q[k];if(A.L+B.L+C.L>budget)break;
    if(A.L*B.L*C.L>=M&&fuse(S,C.x)===K)ans.push([A.m,B.m,C.m]);
   }
  }
 }
 return ans;
}
const total=mixed(58,58),cap=mixed(66,22);
ok(JSON.stringify(total)==="[[9,19,97],[9,19,321]]"&&cap.length===340,"mixed thresholds");
for(const masks of total){
 const [A,B,C]=masks.map(m=>sets.find(S=>S.m===m).x),hits=new Uint16Array(M);
 for(const a of A)for(const b of B)for(const c of C)hits[(a+b+c)%M]++;
 console.log({masks,sizes:[A.length,B.length,C.length],singletons:hits.filter(x=>x===1).length});
}
console.log({singleBanks:singles.length,minimaxBanks:cap.length});
```
