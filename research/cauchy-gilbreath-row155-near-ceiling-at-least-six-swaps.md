# The 4256-read near-bank cannot be repaired with fewer than six replacements

For [Parmenides's 4256 balanced distinct reads](https://github.com/eliottcassidy2000/abstract-structures/blob/f8546cde18d077f0e87b17624f3667fe989fe733/concepts/marked-path-jet-comparison/gilbreath-row155-2240-near-optimal-physical-bank.md), at least **six removals and six additions** are needed to reach all pair distances 2240. This strengthens the [no-three-swaps census](https://github.com/eliottcassidy2000/math/blob/5bc894bd47769fdcdde67f5a0ad5044d9455f205/research/riemann-gilbreath-row155-near-ceiling-no-three-swaps.md) by a rank obstruction, not a larger swap search. It does not exclude another 4256-read bank. A length-4256 bank with minimum distance 2240 must be uniform and balanced by equality in the pair count.

Let E be the symmetric matrix of half-excess distances of the near-bank, with zero diagonal. It has rank 10 over Q and mod 3. Its row for word label 9 is identically zero. In sign coordinates a k-replacement repair changes the Gram matrix by -4E up to the choice of subtraction order. With the 2k changed sign columns in a matrix X, this is X J X^T for diagonal J with k positive and k negative entries. For k<5 the rank bound is immediate. For k=5 rank 10 forces col(X)=col(E); every vector there is zero on label 9. No sign column can vanish there. Thus k is at least six.

At k=6, if X has rank r, Sylvester's rank inequality gives 10≥2r−12. Its column space contains col(E), and the nonzero entry at label 9 forces r>10. Hence r=11. Normalize every changed column to +1 at label 9; all pairwise differences of these normalized columns lie in col(E), because its codimension in col(X) is exactly one. Consequently all twelve changed cut types belong to a single residue class modulo the column space of E over F3. The transfer to F3 is valid because rank 10 survives mod 3: choose ten columns with a 10-by-10 minor invertible mod 3, and recover the rational coefficients of any integral difference by that minor, using denominators prime to 3. There are exactly 191 classes for balanced masks, and just 72 contain at least six selected and six unused types. This gives a necessary filter for a six-swap repair, not existence or exclusion at six.

Replay using the contiguous hex from the fenced literal certificate in the source as `packed`.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const expected=[[0,1,-1],[0,17,1],[1,6,-1],[1,8,1],[1,13,1],[2,10,-1],[2,14,1],[3,10,1],[3,14,-1],[4,11,1],[4,12,-1],[5,11,-1],[5,12,1],[6,13,-1],[6,14,1],[6,17,1],[7,11,1],[7,17,-1],[8,11,-1],[11,12,1],[11,13,-1],[12,17,-1],[13,18,1],[14,18,-1]];
const par=x=>{let a=0;for(;x;x&=x-1)a^=1;return a;};
const bank=[...packed.replace(/\s/g,"").matchAll(/.{4}/g)].map(x=>parseInt(x[0],16));
const A=Array.from({length:32768},(_,m)=>m).filter(m=>C.reduce((s,x)=>s+par(x&m),0)===10);
const S=new Set(bank);
if(bank.length!==4256||S.size!==4256||bank.some(m=>!A.includes(m)))throw Error("inventory");
const E=C.map((x,i)=>C.map((y,j)=>i===j?0:(bank.reduce((s,m)=>s+par((x^y)&m),0)-2240)/2));
if(JSON.stringify(E.flatMap((r,i)=>r.flatMap((v,j)=>i<j&&v?[[i,j,v]]:[])))!==JSON.stringify(expected))throw Error("residual");
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const R=E.map(v=>v.map(BigInt));let rank=0;
for(let j=0;j<20;j++){
 const i=R.findIndex((v,i)=>i>=rank&&v[j]!==0n);if(i<0)continue;
 [R[i],R[rank]]=[R[rank],R[i]];
 for(let i=rank+1;i<20;i++)if(R[i][j]!==0n){
  const v=R[i].map((x,k)=>x*R[rank][j]-R[i][j]*R[rank][k]);
  const g=v.reduce(gcd,0n);R[i]=g?v.map(x=>x/g):v;
 }
 rank++;
}
const mod=x=>(x%3+3)%3,basis=[];
const reduce=v=>{for(const [i,w] of basis){const c=v[i];v=v.map((z,j)=>mod(z-c*w[j]));}return v;};
for(let j=0;j<20;j++){
 const v=reduce(E.map(w=>mod(w[j]))),i=v.findIndex(x=>x);
 if(i>=0)basis.push([i,v.map(z=>mod(z*v[i]))]);
}
if(rank!==10||basis.length!==10||E[9].some(x=>x))throw Error("rank");
const classes=new Map();
for(const m of A){
 const key=reduce(C.map(x=>par(m&(x^C[9]))?2:1)).join("");
 if(!classes.has(key))classes.set(key,[0,0]);
 classes.get(key)[+S.has(m)]++;
}
if(classes.size!==191||[...classes.values()].filter(([a,b])=>a>=6&&b>=6).length!==72)throw Error("six-swap filter");
```
