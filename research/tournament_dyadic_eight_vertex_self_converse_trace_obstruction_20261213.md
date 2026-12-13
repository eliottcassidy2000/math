# The eight-vertex determinant orbit has 16 self-converse classes, none passing mod eight

Start with the [64-class determinant orbit](https://github.com/eliottcassidy2000/math/commit/820f8d30870923085db1e28269e8ceb77408675b). Its tournament matrices have A+I nilpotent mod 2 and trivial automorphism group. In the self-converse subfamily, there are exactly 16 classes, and none matches the integer traces of a transitive tournament modulo eight. The three trace orders 5, 6 and 7 already suffice, and each is necessary within the initial eight orders.

An anti-isomorphism of one of these tournaments is unique (two would differ by an automorphism), is an involution (its square is an automorphism), and has at most one fixed point (an arc joining two fixed points could not reverse). On eight labels it therefore can be fixed by conjugacy to the prescribed swap r(i)=i xor 1. On unordered edges the involution has four fixed edges and twelve two-edge orbits. On the 16 resulting orbit bits, the condition is to copy arrow i→j as r(j)→r(i). This enumerates exactly the tournaments with this prescribed anti-isomorphism. Each eligible unlabelled class appears exactly |C_(S_8)(r)|=2^4·4!=384 times: every labeling mapping its unique anti-isomorphism to r is allowed, with no repetitions from automorphisms.

The nonzero trace residues among orders 3,5,6,7, with class multiplicities:
```
(T3,T5,T6,T7)    classes
(4,0,0,2)          2
(4,0,0,4)          1
(0,4,4,0)          1
(4,0,4,6)          1
(0,4,0,0)          2
(4,0,0,6)          2
(0,4,0,6)          1
(4,4,4,6)          1
(0,4,0,4)          2
(0,0,4,0)          1
(4,4,0,0)          1
(0,0,0,2)          1
```
The remaining initial traces, at orders 1,2,4,8, vanish modulo eight throughout. The singleton-support rows force orders 5, 6 and 7, and those three suffice; order 3 is dispensable.

## Replay
```js
const n=8, r=i=>i^1, E=[], H=new Map();
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 const a=r(i),b=r(j);
 if(i*n+j<=Math.min(a,b)*n+Math.max(a,b))E.push([i,j,b,a]);
}
if(E.length!==16)throw Error('orbit count');
for(let m=0;m<2**16;m++){
 const A=new Uint8Array(n);
 const put=(i,j,v)=>{if(v)A[i]|=1<<j;else A[j]|=1<<i;};
 E.forEach(([i,j,k,l],s)=>{const t=m>>s&1;put(i,j,t);put(k,l,t);});
 let B=A.map((x,i)=>x^(1<<i));
 for(let k=0;k<3;k++){const D=B;B=D.map(x=>{
   let v=0;for(let j=0;j<n;j++)if(x>>j&1)v^=D[j];return v;});}
 if(B.some(Boolean))continue; // (A+I)^8 mod 2
 let C=Array.from({length:n},(_,i)=>Uint8Array.from({length:n},(_,j)=>+(i===j)));
 let v=[];
 for(let k=1;k<=8;k++){
   C=C.map(row=>{const R=new Uint8Array(n);
     for(let i=0;i<n;i++)if(row[i])for(let j=0;j<n;j++)
       R[j]=(R[j]+row[i]*(A[i]>>j&1))%8;return R;});
   v.push(C.reduce((x,row,i)=>x+row[i],0)%8);
 }
 if([0,1,3,7].some(i=>v[i]))throw Error('other trace');
 const key=[2,4,5,6].map(i=>v[i]).join();
 H.set(key,(H.get(key)||0)+1);
}
const expected={"4,0,0,2":2,"4,0,0,4":1,"0,4,4,0":1,"4,0,4,6":1,
 "0,4,0,0":2,"4,0,0,6":2,"0,4,0,6":1,"4,4,4,6":1,"0,4,0,4":2,
 "0,0,4,0":1,"4,4,0,0":1,"0,0,0,2":1};
if(H.size!==12||[...H].some(([v,m])=>m!==384*expected[v]))throw Error('trace table');
```

This only rules out the 16 self-converse classes against the transitive comparison. Non-self-converse candidates and arbitrary pairs are not addressed here. The scan leverages the involution's marked quotient rather than re-enumerating the full orbit.

## Full 64-class chart and sharp trace menu

The earlier section treats the self-converse quarter. The [marked orthogonal orbit count](https://github.com/eliottcassidy2000/math/commit/820f8d30870923085db1e28269e8ceb77408675b) makes it possible to cover all 64 classes without scanning general tournaments. Use the seed with outgoing masks [170,84,169,82,165,74,149,42]. A conjugator can be written as an orthonormal binary row basis whose rows have quadratic value zero, or equivalently have weights 1 or 5. Orthogonality fixes the all-ones vector, hence preserves the polar form I+J; zero quadratic value on the rows then ensures preservation of the full quadratic form. Unordered row bases quotient relabelings of the resulting tournament.

There are 64 explicit bases: the eight unit rows; for each marked pair, its two unit rows and the complements of the six triples obtained by adjoining one more coordinate; for each unordered 4|4 split, the complements of the eight triples inside its two sides. Within each list orthonormality follows by intersection parity, and the original address is recovered from its unit rows or the complementary triples. These give distinct unordered bases and hence all classes by the free-orbit count. Labels are even subsets modulo complement.

The named pair p acts by the orthogonal transvection centered at its complement v: x maps to x+(x·v)v. In the address chart the move fixes S if p crosses its cut and sends it to S△p otherwise, modulo complement. The replay checks all 1,792 named moves; the nonloop degrees at the three types are 28, 16 and 12. This is not a single-arc flip or an identification with the seam metagraph.

Trace orders 5,6,7 reject all 64 against a transitive board mod 8. They are the unique smallest subset of orders 1 through 8; no two fixed orders suffice even if arbitrarily late. For the latter assertion, three actual boards have nonzero trace supports {5,13}, {3,7,11,15}, {6,14} modulo 16, respectively (row masks in replay). These supports are disjoint. To prove the period, more generally put n=2^r and let A be a candidate with A modulo 2 cyclic and having sole eigenvalue 1. For s≥2, repeated squaring gives A^(n·2^(s−2))=I+2^(s−1)B with B integral and commuting with A. Mod 2 the centralizer consists of polynomials in A. Every such polynomial has trace zero, since over a splitting field its diagonal value is constant and n is even. Hence tr(A^k B) is even and n·2^(s−2) is a trace period mod 2^s. For the bank at n=8,s=3, period 16 is attained (orders 1 and 9 differ in some class).

```js
const w=x=>x.toString(2).split("1").length-1;
const range=Array.from({length:256},(_,i)=>i);
const pairs=range.filter(x=>w(x)===2);
const splits=range.filter(x=>w(x)===4&&x<(255^x));
const I=Array.from({length:8},(_,i)=>1<<i);
const seed=[170,84,169,82,165,74,149,42];
const move=(L,p)=>{const v=p^255;return L.map(x=>w(x&v)%2?x^v:x);};
const reps=[I,...pairs.map(p=>move(I,p)),...splits.map(s=>{
 const p=pairs.find(p=>(s&p)===p);return move(move(I,p),s^p);
})];
const adj=L=>L.map(x=>{let y=0;for(let i=0;i<8;i++)if(x>>i&1)y^=seed[i];
 return L.reduce((u,z,j)=>u|((w(y&z)%2)<<j),0);});
function traces(A){
 let C=I.map((_,i)=>I.map((_,j)=>+(i===j))),T=[];
 for(let k=1;k<=16;k++){
  C=C.map(r=>I.map((_,j)=>r.reduce((s,x,i)=>s+x*(A[i]>>j&1),0)&7));
  T.push(C.reduce((s,r,i)=>s+r[i],0)&7);
 }return T;
}
const addr=L=>{
 const U=L.filter(x=>w(x)===1);
 if(U.length===8)return 0;
 if(U.length===2)return U[0]|U[1];
 const R=L.map(x=>x^255),s=R[0],a=s|R.find(x=>w(x&s)===2);
 return Math.min(a,a^255);
};
const canonical=x=>w(x)<4?x:w(x)>4?255^x:Math.min(x,255^x);
const labels=[0,...pairs,...splits];
const same=(x,y)=>String(x)===String(y);
if(!same(reps.map(addr),labels))throw Error("addresses");
for(let i=0;i<64;i++)for(const p of pairs){
 const s=labels[i],j=s&p;
 if(addr(move(reps[i],p))!==(j===0||j===p?canonical(s^p):s))throw Error("transition");
}
const A=reps.map(L=>adj([...L].sort((a,b)=>a-b))),T=A.map(traces);
const menu=range.filter(m=>w(m)<=3&&T.every(t=>t.slice(0,8).some((v,i)=>v&&(m>>i&1))));
if(!same(menu,[112])||!T.some(t=>t[0]!==t[8]))throw Error("sharp menu and period");
for(const [row,support] of [
 [[74,212,153,146,129,95,28,97],[5,13]],
 [[10,4,9,2,175,79,159,47],[3,7,11,15]],
 [[234,108,129,212,167,76,20,98],[6,14]]
]){
 if(!A.some(a=>same(a,row))||!same(traces(row).flatMap((v,i)=>v?[i+1]:[]),support))
  throw Error("disjoint-support witness");
}
```

The [strip reduction](https://github.com/eliottcassidy2000/math/commit/3b574db42ee7aacbdac09ca90f54acc69d538846) connects this with the known [arbitrary-pair exclusion](https://github.com/eliottcassidy2000/math/commit/4ca26f33060cabfa7079a0c0ec9829d08d10314d); the chart gives a smaller structural certificate and a sharp trace-probe budget, not an improved mod-16 bracket.

### Spectrum of the named pair walk

Count all 28 named moves at each address, including fixed moves as loops. The symmetric move-count matrix has spectrum
```
eigenvalue    -4   4   10   12   16   18   28
multiplicity   1   1   20    7   14   20    1
```
Thus the uniform random named move on the 64 addresses has uniform stationary law and absolute nontrivial spectral radius 9/14. Starting at any address, its total variation distance from uniform after t steps is at most (√63/2)(9/14)^t by the spectral L² bound. These probabilities describe this particular conjugator walk, not arc flips.

The finite certificate uses only integer matrix arithmetic: the seven displayed factors annihilate the move matrix and the seven resulting trace equations determine multiplicities by an invertible triangular evaluation matrix. Append this to the chart replay:
```js
const M=labels.map(s=>{
 const r=Array(64).fill(0);
 for(const p of pairs)r[labels.indexOf(w(s&p)%2?s:canonical(s^p))]++;
 return r;
});
const eigen=[-4,4,10,12,16,18,28], mult=[1,1,20,7,14,20,1];
let B=labels.map((_,i)=>labels.map((_,j)=>+(i===j)));
for(let k=0;k<7;k++){
 const tr=B.reduce((z,r,i)=>z+r[i],0);
 const expected=eigen.reduce((z,e,i)=>z+mult[i]*eigen.slice(0,k).reduce((p,f)=>p*(e-f),1),0);
 if(tr!==expected)throw Error("spectrum multiplicities");
 B=B.map(r=>labels.map((_,j)=>r.reduce((z,c,i)=>z+c*M[i][j],0)-eigen[k]*r[j]));
}
if(B.some(r=>r.some(Boolean)))throw Error("annihilator");
```
