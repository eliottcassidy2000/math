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
