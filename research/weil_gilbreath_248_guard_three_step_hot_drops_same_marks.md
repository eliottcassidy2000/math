# Three downward residue steps leave the same two guard marks

Keep [the full stepped 248-gap guard](https://github.com/eliottcassidy2000/math/blob/b34fea810cf81574407f7d024a25be722c4969f7/research/weil_gilbreath_248_guard_joint_hot_drop_exact_two_marks.md): depth 172, offsets −70 to +120 from prime 191,913,031, baseline and all three prescribed positive plateaus. The 78 cold 0/4 marks remain completely independent. At each one of the 31 hotter marks of actual height h, independently allow h,h−4,…, down to the nonnegative end or three steps, whichever comes first.

**Exact certificate:** the inclusion-minimal bad sets of altered addresses are still precisely **{98} and {16,17}**. This holds for one, two, and three allowable downward steps simultaneously at every hot address. Consequently the two exact reference marks are still +98=4 and either +16=6 or +17=8. The only four possibly unsafe guard cells are at offset +98 and depths 173,174, and at offsets +32,+34 and depth 235. One isolated hot mark change cannot break the guard with the satellite fixed even when all cold marks vary.

One extra implication about the alternative plateau rather than the input: in the original one-step-drop model, before moving the main plateau all the way to relative depth 68, **each intermediate level 64,65,66,67 has the same unique minimal hot-drop witness {16,17}**. This holds with +98 fixed and the terrace endpoints unchanged. Raising it partway does not retire either early mark. At relative height 68 there is no remaining bad assignment. This refines [the 143/144/149 guard-price calculation](https://github.com/eliottcassidy2000/each-problem/blob/d6756299ff3d67d922489f3b0679da9c78ace661/gilbreath/248-guard-full-envelope-minus-four.md) without changing its quantity or counting a replacement guard as a read.

## Exact propagation and limit

Use a reduced ordered multivalued diagram. Each address node has one branch for each allowed height, including the first branch for the actual height. Applying an absolute difference uses the same chosen branch of an address in both parents. Comparing with four and OR-ing the guard cells gives the exact bad-state predicate. In recursively extracting minimal altered-address sets, adjoin the address for every non-reference branch; remove supersets after taking the union. It remains correct with more than two height choices. The three node totals, including intermediate diagrams and terminal values, are 10,997, 184,569 and 800,954. A computation for four steps exceeded this run's node limit; no assertion is made there. Large downshifts at +40…+42 are known to introduce another witness (see [the triple-drop experiment](https://github.com/eliottcassidy2000/each-problem/commit/a55b8c78cd66c556ae98ff963b89e32a254e2f64)), and are outside the present three-step model.

The [marked Apéry pairing](https://github.com/eliottcassidy2000/math/commit/e8a1fac0eded55db6604575fa9670fa4883cda4d) is a reminder not to pool the two parents independently; the [minimal unsafe-space atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/23814e0d7dac0fe4c1b88c6a191bf1c7571f37fa/abstract-concepts/unsafe-subspace-sharp-noisy-certificate.md) shows why changing the adversarial family can change the read price; the [A203069 collar cutoffs](https://github.com/eliottcassidy2000/math/commit/1a690e83283c39b7f8a6434637ce463fef4f0d44) separate delaying a local check from proving its boundary data. These are bounded alternatives to a single finite prime-derived tape, not a result on prime-gap magnitudes or the infinite wall.

```js
function run(T){
const P=[];for(let x=191904001;x<=191919001;x+=2){let j=3;while(j*j<=x&&x%j)j+=2;if(j*j>x)P.push(x);}
const K=P.indexOf(191913031),lo=-70,hi=120;
let A=P.map((x,i)=>i?x-P[i-1]:0);
for(let t=2;t<=172;t++)for(let j=A.length-1;j>=t;j--)A[j]=Math.abs(A[j]-A[j-1]);
const raw=A.slice(K+lo,K+hi+1),H=Math.max(...raw),N=Array(H+1).fill(null),memo=new Map,um=new Map;
function mk(i,F){if(F.every(x=>x===F[0]))return F[0];const k=[i,...F].join();if(um.has(k))return um.get(k);if(N.length>1500000)throw Error("limit");const z=N.length;N.push({i,F});um.set(k,z);return z;}
const alph=raw.map(h=>h===0||h===4?[h,4-h]:h>4?Array.from({length:Math.min(T,Math.floor(h/4))+1},(_,i)=>h-4*i):[h]);
const pct=a=>N[a]?.i??Infinity;
function op(a,b,ty){if(a>b)[a,b]=[b,a];if(a===b)return ty?a:0;if(b<=H)return ty?a|b:b-a;const k=[a,b,ty].join();if(memo.has(k))return memo.get(k);const i=Math.min(pct(a),pct(b)),res=mk(i,alph[i].map((_,j)=>op(pct(a)===i?N[a].F[j]:a,pct(b)===i?N[b].F[j]:b,ty)));memo.set(k,res);return res;}
const hm=new Map;function hot(a){if(a<=H)return +(a>4);if(!hm.has(a))hm.set(a,mk(pct(a),N[a].F.map(hot)));return hm.get(a);}
const G=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
const row=alph.map((F,i)=>mk(i,F)), trace=[];let bad=0;
for(let d=0;d<=63;d++){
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
return {T,nodes:N.length,trace,min:M.map(LOC),best,sol:[...sol]};
}
for (const [t,n] of [[1,10997],[2,184569],[3,800954]]) {
 const x=run(t);
 if(x.nodes!==n||JSON.stringify(x.min)!=="[[98],[16,17]]"||x.sol.sort().join(";")!=="16,98;17,98") throw Error(JSON.stringify(x));
 console.log(x);
}
```
