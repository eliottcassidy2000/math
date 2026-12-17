# Five optimal strict hybrid banks correct one wrong bit at sharp four-gram width

Mix two types of physical sensors: a threshold at one gap slot (with threshold chosen from its pinned four-gram record), or a fixed directed strict comparison of two gap slots. Addresses are fixed before reading; at most one sensor per slot or unordered pair, with no rereads. In this strict-only model the optimum is **five**. Every optimum contains thresholds at slots **5, 7, 9** and the bit **5<9**. The fifth sensor can be one of:
- a threshold at slot 8;
- the strict bit 4<8, 4<9, 8<9, or 9<8.

In particular, there is an optimum using no equality sensor and only one pairwise bit. This refines [Hadamard's mixed-sensor budget](https://github.com/eliottcassidy2000/math/blob/5e122be135ba78f7e5de1685763acf8cb34ca513/research/gilbreath-width-thirteen-mixed-sensor-sharp-fault-budgets.md), in which equality sensors are also allowed. Opposite arrows on the same physical pair are not counted as independent sensors.

For an ambiguous record there are exactly two candidates. At a differing slot a threshold between the candidates gives one distinguishing bit; elsewhere a threshold cannot distinguish them. A fixed strict comparison gives another bit precisely where its truth changes. Correcting one adversarial reversal is therefore equivalent to a distance of at least three on every such pair. Five literal common-wheel witnesses force the five banks below (and rule out all smaller banks) by an exact finite multicover check. Sufficiency applies the [exact bounded-label reduction](https://github.com/eliottcassidy2000/math/blob/27112dba58a6e9db1963f188851145819308ca96/research/gilbreath-fourgram-sharp-fixed-two-comparison-bits.md) to the retained banks, discarding an order type as soon as three readings differ. At every dangerous order there is exactly one unknown nonfinal label and it has a fixed upper bound. The possible unbounded final label is handled by the exact right-edge preimages or a local impossibility, as in the source. No finite height cap and no consecutive-prime claim.

## Replay

Retain the pinned source JavaScript through `const K=[...keep.values()];`, then append the following.

```js
const Q=[];for(let i=0;i<13;i++)for(let j=i+1;j<13;j++)Q.push([i,j],[j,i]);
for(let i=4;i<=8;i++)Q.push([i]);
const key=Q.map(q=>q.slice().sort((x,y)=>x-y).join());
const d=w=>{let j=0;while(w.length&&w[0]===1){w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));j++;}return j;};
const W=[[[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40]],[[1,2,4,8,10,8,10,8,9,10,8,10,8],[1,2,4,8,10,8,9,10,8,10,8,10,8]],[[1,2,4,8,10,8,10,8,79,8,10,8,1],[1,2,4,8,10,8,79,8,10,8,10,8,1]],[[1,2,4,8,10,8,10,23,4,8,10,23,1],[1,2,4,8,10,23,4,8,10,8,10,23,1]],[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1]]];
const C=W.map(([a,b])=>{
 if(sig(a)!==sig(b)||a.slice(0,4).join()!==b.slice(0,4).join()||a.slice(-4).join()!==b.slice(-4).join()||d(a)===d(b))throw Error('witness');
 for(const p of [3,5,7,11,13,17,19,23]){
   let m=new Set([0]);for(const w of [a,b]){let x=0;for(const y of w){x=(x+y)%p;m.add(x);}}
   if(m.size===p)throw Error('wheel');
 }
 return Q.flatMap(([i,j],s)=>(j==null?a[i]!==b[i]:(a[i]<a[j])!==(b[i]<b[j]))?[s]:[]);
});
const need=new Map(), use=[], U=new Set();
function search(){
 let pick=null;for(const row of C){
  const n=3-row.filter(i=>use.includes(i)).length;if(n<=0)continue;
  const L=row.filter(i=>!U.has(key[i]));if(n>L.length||n>5-use.length)return;
  if(!pick||L.length<pick.length)pick=L;
 }
 if(!pick){const b=use.slice().sort((a,b)=>a-b);need.set(b.join(),b);return;}
 for(const i of pick){use.push(i);U.add(key[i]);search();U.delete(key[i]);use.pop();}
}
search();
if([...need.keys()].sort().join('|')!=="72,90,156,158,160|74,90,156,158,160|90,126,156,158,160|90,127,156,158,160|90,156,158,159,160")throw Error('exact lower bank family');
for(const ids of need.values()){
 const bank=ids.map(i=>Q[i]),bad=[];
 for(const [a,b,V] of K)for(const o of perm(V.map((_,i)=>i))){const ff=o.filter(i=>V[i]!=null).map(i=>V[i]);if(ff.some((x,i)=>i&&ff[i-1]>x))continue;const s=(w,i,j)=>o.indexOf(w[i])<o.indexOf(w[j]);if(bank.filter(([i,j])=>j==null?a[i]!==b[i]:s(a,i,j)!==s(b,i,j)).length>=3)continue;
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


 if(bad.length)throw Error('bank fails');
}
```
