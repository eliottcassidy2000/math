# Endpoint and span pins remove every cap-14 collision, at every width

Suppose a positive half-gap tape has ordinary gaps at most **14**, with at most two ordinary gaps above 8 in the window. Its reliable data are first-row parity, all adjacent comparison signs throughout its triangle, and the exact outer gaps and total span. For any admissible width, these data recover the **whole word**, not merely its first positive hot depth. No extra second-bit read is needed.

The ordinary cap is sharp for this statement: at cap **16** the [two actual span-48 prime words](./littlewood-gilbreath-pinned-steinhaus-bit-distance.md) agree on every pinned datum, and even disagree on the first hot depth. Thus the two extra endpoint values and the span are qualitatively different from another batch of parity reads.

**Proof.** Start with the [unrestricted collision-pair recurrence](./fermat-gilbreath-parity-sign-collision-extinction-all-widths.md): unequal equal-transcript pairs inherit a distinct equal-transcript prefix or suffix, so both one-cell extensions of the collision pool enumerate the next pool. Use no pins during that recursion; trimming can destroy equal span and equal outer gaps. Apply the pins only to each completed pool. Through lengths 1–15 the unrestricted pair counts are 9,58,103,132,123,90,76,78,63,52,36,30,22,10,2, and not one pair passes the pin test. At length 16 the unrestricted pool vanishes, proving the claim at every later length.

For actual consecutive primes starting above 17, windows of length at most 16 meet the admissibility requirement automatically. At larger lengths the local length-16 windows alone recover the entire word, so no global admissibility assumption on the large window is needed. This is an observation theorem for a capped local model, not cooling or descent at the prime-2 wall.

```js
function key(w){
 let a=w, t=w.map(x=>x%2).join("")+"/";
 for(let n=w.length;n>1;n--){
   a=a.slice(1).map((x,i)=>x-a[i]);
   t+=a.map(x=>1+Math.sign(x)).join("");
   a=a.map(Math.abs);
 }
 return t;
}
function ok(w){
 if(w.filter(x=>x>4).length>2)return false;
 const B=[0];for(const x of w)B.push(B.at(-1)+2*x);
 return [3,5,7,11,13,17].filter(p=>p<=B.length)
   .every(p=>new Set(B.map(x=>x%p)).size<p);
}
const C=7,P0=new Map();
for(let a=1;a<=C;a++)for(let b=a+2;b<=C;b+=2)P0.set(a+":"+b,[[a],[b]]);
const want=[9,58,103,132,123,90,76,78,63,52,36,30,22,10,2,0];
let current=P0;
for(let n=1;n<=16;n++){
 if(current.size!==want[n-1])throw Error("collision count");
 for(const [u,v] of current.values())
   if(u[0]===v[0] && u.at(-1)===v.at(-1)
     && u.reduce((s,x,i)=>s+x-v[i],0)===0)throw Error("pinned collision");
 if(!current.size)break;
 const next=new Map(), cache=new Map();
 function read(x){
   const s=x.join(",");
   if(!cache.has(s))cache.set(s,ok(x)?key(x):null);
   return cache.get(s);
 }
 for(const [u,v] of current.values())
 for(let a=1;a<=C;a++)for(let b=a%2||2;b<=C;b+=2)
 for(const left of [false,true]){
   const x=left?[a,...u]:[...u,a],y=left?[b,...v]:[...v,b];
   const s=x.join(","),t=y.join(","), id=s<t?s+":"+t:t+":"+s;
   if(next.has(id))continue;
   const k=read(x);
   if(k!==null&&k===read(y))next.set(id,[x,y]);
 }
 current=next;
}
```
