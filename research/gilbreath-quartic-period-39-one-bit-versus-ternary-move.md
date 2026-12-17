# The 39-phase walk depends on which state is the middle one

In the [period-39 replay](https://github.com/eliottcassidy2000/each-problem/blob/33fa8e12f40ba36cedc9fa0bc31aff8b706f200b/gilbreath/quartic-alias-universal-one-move-replay.js) the three digits are 0=neither, 1=first request, 2=opposite request. Its adjacency is absolute digit difference 1. This makes **first request** the middle state, and allows replacing it directly by its opposite; that is not one request-bit addition or removal. On the physical graph, neither is the middle.

With the physical graph, period 39 fails already at intercept b=3 and the two adjacent phases j≡13,14 (mod 39). The safe sets each contain 27 palettes: phase 13 forces +66 and phase 14 forces −24, opposing requests. Every pair of safe palettes across the seam differs in at least two actual request bits. Hence no path spans the two phases at this intercept, even without an overlap guard. This rules out **every** period L with gcd(L,15015)=39 for that same intercept. It is not a bound for other gcds.

The replay below gathers every actual stop in a phase by CRT. The two safe sets are exactly the named coordinate fibers; this is stronger than just exhibiting some incompatible choices.

```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const E=Array.from({length:256},(_,e)=>e).filter(e=>!(e&(e>>4)&15));
const banks=E.map(e=>shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).map(x=>x[0]));
const adj=E.map((e,i)=>E.map((x,j)=>[x^e,j]).filter(([x])=>x===0||(x&(x-1))===0).map(x=>x[1]));

const safe=[13,14].map(t=>{
 const S=new Set(f.flatMap((v,j)=>j%39===t?[norm(v+3)]:[]));
 return E.filter((e,i)=>!banks[i].some(x=>S.has(x)));
});
if(safe[0].join()!==E.filter(e=>e&4).join()||
   safe[1].join()!==E.filter(e=>e&64).join()||
   safe.some(x=>x.length!==27)||
   safe[0].some(a=>safe[1].some(b=>adj[E.indexOf(a)].includes(E.indexOf(b))))) throw Error("39 seam");
```
