# A single upward step changes the exact 248-gap guard certificate

Use the [depth-172 stepped guard at prime 191,913,031](https://github.com/eliottcassidy2000/math/blob/b34fea810cf81574407f7d024a25be722c4969f7/research/weil_gilbreath_248_guard_joint_hot_drop_exact_two_marks.md), offsets −70 through +120. Keep actual 2's exact and independently replace each actual 0 or 4 by either 0 or 4. At each of the 31 hotter addresses with height h>4, allow h−4, h, h+4 independently. These are magnitude completions with prescribed residues, not alternate prime windows.

**Eight exact named heights are necessary and sufficient** in this two-sided model. All minimum banks fix +11,+43,+96,+97,+98,+107, one of +16/+17, and one of +104/+105. The old two-check result relied on the direction of the magnitude envelope, not just its width or residues. In particular, changing only +11 from 56 to 60 produces heights 8 at +32 and +34, at depth 235.

## Sufficiency, sharpness, and a one-sided alternative

Five singleton upward edits break the guard: +11→60, +43→28, +96→10, +97→10, +107→10. The cold edit +98→0 still breaks it, as does the paired drop (+16,+17)→(2,4). A new pair of rises (+104,+105)→(12,10) gives heights 6 at +105 and +106 at depth 176. These eight supports are disjoint. Hence every valid bank must hit them all. After fixing the five singleton hot addresses, the only inclusion-minimal bad supports left in the exact shared-source diagram are {98}, {16,17}, and {104,105}; hitting these proves sufficiency for all four banks.

One may instead fix only +98 and either +16 or +17 exactly, provided the upper bounds at +11,+43,+96,+97,+104,+106,+107 equal the corresponding reference heights (respectively 56,24,6,6,8,6,6). All seven may still drop by four, and all other hot addresses retain both directions. This is a different collection of assumptions, not a claim that two exact reads alone verify it. Swapping the bound on +104 for a bound on +105 fails, even with the same two exact checks: changing (+104,+105,+106,+107) to (12,2,2,2) yields 8 at +108 at depth 176. Its dependency cone starts at +104 and has successive rows
```
12  2  2  2  0
10  0  0  2
10  0  2
10  2
 8
```
The failure is joint: no proper subset of these four edits reproduces a failure in this latter supplied envelope. Thus even an apparently interchangeable choice of an exact mark need not remain interchangeable when weakened to an upper bound.

The [one-sided guard budget](https://github.com/eliottcassidy2000/each-problem/blob/d6756299ff3d67d922489f3b0679da9c78ace661/gilbreath/248-guard-full-envelope-minus-four.md) changes the guard shape and is a separate optimization. The [shared-witness translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/project11-two-axis-quotients-to-finite-mark-jointness.md) and [unsafe-space atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/23814e0d7dac0fe4c1b88c6a191bf1c7571f37fa/abstract-concepts/unsafe-subspace-sharp-noisy-certificate.md) explain why one must reuse the same source choices and recompute unsafe supports when enlarging an envelope. None of these supplied caps follows from a prime-gap theorem.

## Exact replay

One variable per source; coincident branches are reduced. Induction on depth proves that evaluating any shared assignment in a node recovers the actual absolute-difference computation for that assignment. The final OR diagram tests all guard cells; recursively discarding nonminimal support supersets is valid even for nonmonotone predicates.

```js

function run(up,down,pins=[],maxd=63){
const P=[];for(let x=191904001;x<=191919001;x+=2){let j=3;while(j*j<=x&&x%j)j+=2;if(j*j>x)P.push(x);}
const K=P.indexOf(191913031),lo=-70,hi=120;
let A=P.map((x,i)=>i?x-P[i-1]:0);
for(let t=2;t<=172;t++)for(let j=A.length-1;j>=t;j--)A[j]=Math.abs(A[j]-A[j-1]);
const raw=A.slice(K+lo,K+hi+1),H=Math.max(...raw)+4,N=Array(H+1).fill(null),memo=new Map,um=new Map;
function mk(i,F){if(F.every(x=>x===F[0]))return F[0];const k=[i,...F].join();if(um.has(k))return um.get(k);if(N.length>1200000)throw Error("limit");const z=N.length;N.push({i,F});um.set(k,z);return z;}
const alph=raw.map((h,i)=>pins.includes(i+lo)?[h]:h===0||h===4?[h,4-h]:h>4?[h,...(up(h,i+lo)?[h+4]:[]),...Array.from({length:Math.min(down,Math.floor(h/4))},(_,i)=>h-4*(i+1))]:[h]);
const pct=a=>N[a]?.i??Infinity;
function op(a,b,ty){if(a>b)[a,b]=[b,a];if(a===b)return ty?a:0;if(b<=H)return ty?a|b:b-a;const k=[a,b,ty].join();if(memo.has(k))return memo.get(k);const i=Math.min(pct(a),pct(b)),res=mk(i,alph[i].map((_,j)=>op(pct(a)===i?N[a].F[j]:a,pct(b)===i?N[b].F[j]:b,ty)));memo.set(k,res);return res;}
const hm=new Map;function hot(a){if(a<=H)return +(a>4);if(!hm.has(a))hm.set(a,mk(pct(a),N[a].F.map(hot)));return hm.get(a);}
const G=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
const row=alph.map((F,i)=>mk(i,F)), trace=[];let bad=0;
for(let d=0;d<=maxd;d++){
 for(let j=lo+d+1;j<=hi;j++)if(d>=G(j)&&d<=Math.max(G(j),G(j-1))){
  const q=hot(row[j-lo]);if(q){bad=op(bad,q,1);trace.push([j,d]);}
 }
 for(let i=row.length-1;i>d;i--)row[i]=op(row[i-1],row[i],0);
}
const mm=new Map, LOC=x=>raw.flatMap((_,i)=>x>>BigInt(i)&1n?[i+lo]:[]);
function min(a){if(a<=H)return a?[0n]:[];if(mm.has(a))return mm.get(a);const {i,F}=N[a],z=1n<<BigInt(i);let all=F.flatMap((id,j)=>min(id).map(x=>j?x|z:x)),M=[];
 for(let x of all){if(M.some(y=>(x&y)===y))continue;M=M.filter(y=>(x&y)!==x);M.push(x);}mm.set(a,M);return M;
}
const M=min(bad),sol=new Set;let best=Infinity;
function hit(x){let L=LOC(x);if(L.length>best)return;const W=M.filter(y=>!(x&y));if(!W.length){if(L.length<best){best=L.length;sol.clear();}sol.add(L.join());return;}if(L.length===best)return;let q=W.reduce((a,b)=>LOC(a).length<=LOC(b).length?a:b);for(let i of LOC(q))hit(x|1n<<BigInt(i-lo));}hit(0n);
return {nodes:N.length,trace,min:M.map(LOC),best,sol:[...sol]};
}

function assert(x){if(!x)throw Error("replay failure");}
const F=[11,43,96,97,107];
const R=run(()=>true,1,F);
assert(R.nodes===287968 && R.min.map(z=>z.join(",")).sort().join(";")==="104,105;16,17;98");
assert(R.sol.sort().join(";")==="16,98,104;16,98,105;17,98,104;17,98,105");
for (const a of [16,17]) for (const b of [104,105]) {
  const caps=[...F,106,b];
  const r=run((_,j)=>!caps.includes(j),1,[a,98]);
  assert(r.min.map(z=>z.join(",")).join(";")===(b===104?"":"104,105,106,107"));
}
```
