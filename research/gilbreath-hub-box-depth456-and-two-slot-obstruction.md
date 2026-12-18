# The cap-291 hub admits 164224 joint words at depth five; at six, only 199–223 obstructs as a pair

This extends the [depth-one through depth-three census](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md) for the cap-291 (15,162) hub, with the five-prime base wheel through 13 and 180 half-gaps per complete return. At each depth, admit each additional prime separately before forming the joint bank.

| Complete returns | Individually permissive additional primes up to the automatic cutoff | Joint words |
|---:|---:|---:|
| 4 | 95 | 83,506 |
| 5 | 115 | 164,224 |
| 6 | 137 | 0 |

At depth four the primes 151,157,167,137,173,149,179,191,223,229 suffice for exactly the full result. At depth five the sufficient list is 149,199,137,193,223,139,179,191,229,233. No minimality claim for those two lists.

**The depth-six obstruction is an exact two-slot witness.** Of all 9,316 unordered pairs of individually permissive primes up to the cutoff, only {199,223} is incompatible. Larger primes are automatic for every physical word, so they introduce no additional pair obstruction. The maximal products of compatible word labels for 199 and 223 have sizes of families 2 and 1 respectively. Compare the two boxes for 199 against the one for 223. One pair of boxes conflicts *only at the third return*, the other *only at the fourth*. Retaining both positions is necessary and sufficient even after existentially forgetting every other word label.

This complements the [unique minimal depth-three bank](https://github.com/eliottcassidy2000/math/blob/827c587d5cfbb32fcce40c2c24ad8adea0583a95/research/gilbreath-hub-depth3-unique-minimal-seven-prime-bank.md) and the [fixed-residue large-prime obstruction law](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-hub-marked-large-prime-obstruction-rank.md): here the two independently selected phases are existential; only the word coordinates are shared.

## Exact representation

For each p the complete-word set is a union of Cartesian products, one per allowed start phase r. Entry j of each box is the 108-bit set of eligible words at r+60060j. Intersect boxes coordinatewise; discard any box with an empty coordinate and any contained in another box. This preserves the exact word language even when the constituent boxes overlap. To count its union without duplicates, partition the 108 labels in the first coordinate by the *set of boxes* in which they occur, then recurse on the surviving suffixes. No expansion into 108^m tuples and no counting of multiple admissible starts as multiple physical words. Every prime p>180m+1 is automatic by the number of offsets of a fixed word.

## Replay

Generate `blocks` by the [five-block replay](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md) as referenced in the depth-three census. Then append:
```js
let O=[[]];for(const B of blocks)O=O.flatMap(A=>B.map(Q=>[...A,...Q]));
O=O.map(w=>[...new Set(w)]);

function primes(n){const p=[];for(let x=2;x<=n;x++)if(p.every(q=>x%q))p.push(x);return p.filter(p=>p>=17);}
const pc=n=>n.toString(2).split('1').length-1;
const boxsize=B=>B.reduce((z,m)=>z*BigInt(pc(m)),1n);
const contained=(A,B)=>A.every((a,i)=>(a&B[i])===a);
function reduce(B){
 let out=[];
 for(const a of B){if(out.some(b=>contained(a,b)))continue;out=out.filter(b=>!contained(b,a));out.push(a);}
 return out;
}
function intersect(A,B){
 const out=[];
 for(const a of A)for(const b of B){const h=[];for(let i=0;i<a.length;i++){const c=a[i]&b[i];if(!c)break;h.push(c);}if(h.length===a.length)out.push(h);}
 return reduce(out);
}
function unionCount(boxes,m,depth=0){
 if(!boxes.length)return 0n;
 if(boxes.length===1||depth===m)return boxsize(boxes[0].slice(depth));
 const sig=new Map();
 for(let i=0;i<108;i++){const k=1n<<BigInt(i);const ids=[];boxes.forEach((b,j)=>{if(b[depth]&k)ids.push(j)});if(!ids.length)continue;const code=ids.join();if(!sig.has(code))sig.set(code,[ids,0]);sig.get(code)[1]++;}
 let n=0n;for(const [ids,c] of sig.values())n+=BigInt(c)*unionCount(ids.map(i=>boxes[i]),m,depth+1);return n;
}
function run(O,m){
 const all=[];
 for(const p of primes(180*m+1)){
  const R=Array(p).fill(0n);
  O.forEach((w,i)=>{const bad=new Set(w.map(o=>(p-o%p)%p)); for(let r=0;r<p;r++)if(!bad.has(r))R[r]|=1n<<BigInt(i);});
  const H=reduce(R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(h=>h.every(Boolean)));
  if(H.length)all.push({p,H,w:H.reduce((s,B)=>s+boxsize(B),0n)});
 }
 all.sort((a,b)=>a.w<b.w?-1:a.w>b.w?1:a.p-b.p);
 let B=all[0].H, count=unionCount(B,m),steps=[[all[0].p,B.length,count.toString()]];
 for(const {p,H} of all.slice(1)){B=intersect(B,H);const n=unionCount(B,m);if(n!==count){count=n;steps.push([p,B.length,n.toString()]);}if(!B.length)break;}
 return {m,p:all.length,n:count.toString(),steps,B,all};
}
for(const [m,n,p] of [[4,"83506",95],[5,"164224",115],[6,"0",137]]){
 const a=run(O,m);
 if(a.n!==n||a.p!==p)throw Error("frontier "+m);
 if(m!==6)continue;
 const none=[];
 for(let i=0;i<a.all.length;i++)for(let j=i+1;j<a.all.length;j++){
  const x=a.all[i],y=a.all[j];
  if(!x.H.some(b=>y.H.some(c=>b.every((u,k)=>u&c[k]))))none.push([x.p,y.p].sort((a,b)=>a-b));
 }
 if(JSON.stringify(none)!=="[[199,223]]")throw Error("pair census");
 const x=a.all.find(v=>v.p===199),y=a.all.find(v=>v.p===223);
 const conflicts=x.H.map(b=>y.H.map(c=>b.flatMap((v,i)=>v&c[i]?[]:[i+1])));
 if(JSON.stringify(conflicts)!=="[[[3]],[[4]]]")throw Error("two-slot certificate");
}
```

The same pair vetoes every longer word whose phase is required to survive both primes, by prefix restriction. It does **not** assert that the recomputed individually permissive bank at every longer depth contains both primes. Finite CRT synchronizes phases only after the common physical word is fixed; these calculations do not show actual consecutive-prime realization or prove Gilbreath.
