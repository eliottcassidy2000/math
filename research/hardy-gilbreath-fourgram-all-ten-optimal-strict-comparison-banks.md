# Exactly ten optimal fixed strict-comparison banks at width thirteen

In the [pinned width-13 four-gram model](https://github.com/eliottcassidy2000/math/blob/27112dba58a6e9db1963f188851145819308ca96/research/gilbreath-fourgram-sharp-fixed-two-comparison-bits.md), *every* optimal fixed bank contains the oriented bit 5<9. Its second bit can be exactly one of
```
4<8, 4<9, 7<5, 8<5, 6<8, 7<10, 8<9, 9<8, 11<8, 8<12.
```
Here the numbers are slots, not gap values. Orientation matters: replacing 5<9 by 9<5 fails for every two-bit bank. This covers separate admissible wheel starts as well as common starts: all five exclusions use common starts, while sufficiency uses the weaker separate-start screening.

Necessity uses five literal pairs. Compute their first failures and retain only two-element subsets of the 156 oriented comparisons that distinguish every pair. Exactly the ten above survive. Sufficiency extends Shannon's bounded-label reduction, with no bound on the numerical size of a tail: for each of the ten banks the finite equality-pattern/order test again entails that every potentially relevant nonfinal unknown is below a fixed numeric label. One can therefore run exactly the same right-edge inversion and residue certificate for each bank. The exact gates concern a wheel model, not realized prime windows.

## Replay

In the JavaScript block of the pinned source above, retain all code up through `const K=[...keep.values()];`. Append the following block. Its last call checks every surviving bank against all 36 live literal-prefix patterns.

```js
const cert=[[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],[6,4]],[[1,2,4,8,10,8,10,8,9,10,8,10,12],[1,2,4,8,10,8,9,10,8,10,8,10,12],[8,6]],[[1,2,4,8,10,8,10,8,79,8,10,8,1],[1,2,4,8,10,8,79,8,10,8,10,8,1],[8,6]],[[1,2,4,8,10,8,10,23,4,8,10,23,1],[1,2,4,8,10,23,4,8,10,8,10,23,1],[7,5]],[[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40],[13,12]]];
const d=w=>{let j=0;while(w.length&&w[0]===1){w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));j++;}return j;};
for(const [a,b,t] of cert){
 if(sig(a)!==sig(b)||a.slice(0,4).join()!==b.slice(0,4).join()||a.slice(-4).join()!==b.slice(-4).join()||
    [d(a),d(b)].join()!==t.join()||t[0]===t[1])throw Error('witness record');
 for(const p of [3,5,7,11,13,17,19,23]){
  const S=new Set([0]);for(const w of [a,b]){let x=0;for(const y of w){x=(x+y)%p; S.add(x);}}
  if(S.size===p)throw Error('common wheel');
 } // For p>=29 there are at most 28 required positions. Mod 2 is automatic.
}
const Q=[];for(let i=0;i<13;i++)for(let j=i+1;j<13;j++)Q.push([i,j],[j,i]);
const hit=(a,b,[i,j])=>(a[i]<a[j])!==(b[i]<b[j]);
const banks=[];for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++)
 if(cert.every(([a,b])=>hit(a,b,Q[i])||hit(a,b,Q[j])))banks.push([Q[i],Q[j]]);
const id=B=>B.map(([i,j])=>[i+1,j+1].join('<')).sort().join('|');
if(banks.map(id).sort().join()!=="11<8|5<9,4<8|5<9,4<9|5<9,5<9|6<8,5<9|7<10,5<9|7<5,5<9|8<12,5<9|8<5,5<9|8<9,5<9|9<8")throw Error('bank list');
for(const bank of banks){
 const bad=[];
 for(const [a,b,V] of K)for(const o of perm(V.map((_,i)=>i))){const ff=o.filter(i=>V[i]!=null).map(i=>V[i]);if(ff.some((x,i)=>i&&ff[i-1]>x))continue;const s=(w,i,j)=>o.indexOf(w[i])<o.indexOf(w[j]);if(!bank.every(([i,j])=>s(a,i,j)===s(b,i,j)))continue;
const v=V.slice(), T=a.at(-1), free=V.map((_,i)=>i).filter(i=>v[i]==null);
 const tailFree=free.includes(T)&&!a.slice(0,-1).includes(T);
 const bounded=free.filter(i=>!tailFree||i!==T); if(bounded.length!==1)throw Error('unexpected free-label layout');for(const i of bounded){let j=o.indexOf(i), U=o.slice(j+1).map(l=>V[l]).find(x=>x!=null);if(U==null)throw Error("unbounded non-tail");for(let q=1;q<U;q++){
 if(V.includes(q))continue;v[i]=q; 
 const ord=()=>{const t=o.filter(j=>v[j]!=null).map(j=>v[j]);return t.every((x,i)=>!i||t[i-1]<x);};if(!ord())continue;
 const wheel=()=>[3,5,7,11,13,17,19,23].every(p=>{
 let live=false;const m=w=>{let x=0,h=1;for(let j of w){x=(x+v[j])%p;h|=1<<x;}return h;};
 const both=()=>m(a)!==(1<<p)-1&&m(b)!==(1<<p)-1;
 if(v[T]!=null)return both();for(let r=0;r<p;r++){v[T]=r;live||=both();}v[T]=null;return live;});
 const A=a.slice(0,-1).map(j=>v[j]),B=b.slice(0,-1).map(j=>v[j]),x=d(A),y=d(B);
 if(!tailFree){if(wheel()&&d(a.map(j=>v[j]))!==d(b.map(j=>v[j])))bad.push([a,b,v.slice()]);continue;}
 if(x!==y){if(wheel())bad.push([a,b,v.slice()]);continue;}
 if(x<12)continue;
 for(const t of new Set([...ex(A),...ex(B)])){v[T]=t;if(ord()&&wheel()&&d([...A,t])!==d([...B,t]))bad.push([a,b,v.slice()]);}v[T]=null;
 }v[i]=null;}
}


 if(bad.length)throw Error('failed bank '+id(bank));
}
```
