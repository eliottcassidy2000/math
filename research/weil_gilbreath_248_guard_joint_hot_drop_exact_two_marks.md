# The full 248-gap guard tolerates each one-step hot drop separately, not all pairs

Start with [the exact one-mark stepped guard](https://github.com/eliottcassidy2000/math/blob/3e32352f42dbc4658a0f860a37405933c5a0bba8/research/weil_gilbreath_248_full_stepped_guard_exact_one_mark.md): offsets −70 through +120 relative to prime 191,913,031, base depth 172, all 0/4 switches independent. Enlarge its supplied input model. Each one of the 31 actual heights h>4 may now also independently be h−4, the smallest downward change preserving its residue modulo four. Heights of 2 remain exact. This is a larger synthetic magnitude model on an actual prime-derived chart, not a new prime row.

**Exact answer:** the only inclusion-minimal bad sets of changed addresses are
```
{98},  {16,17}.
```
Therefore **two exact depth-172 heights** are necessary and sufficient to certify the specified original guard around the actual reference within this enlarged model. One must be +98, and either +16 or +17 may be the other. The actual hot heights at +16 and +17 are 6 and 8, ending at primes 191,913,247 and 191,913,301. Lowering both to 2 and 4, with every other height unchanged, creates two heights of 8 on the plateau at depth 235 (end offsets +32 and +34). No isolated hot drop can violate the guard on any of the cold completions if +98 is held at 4. The original +98-alone witness still breaks the falls ending there at depths 173 and 174, and those are the only other guard cells with nonconstant cap verdicts in the expanded model.

For a certificate near the actual input, the second exact named mark may instead be replaced by the raw interval sum at +16 through +17 being at least 10. The two sites are adjacent and both values can only go down by four: their sum is 14, 10 or 6, and only 6 allows both drops. This is a sufficient condition, not a claim that every completion with both drops breaks. There are 109 independent binary input marks altogether, of which 28 occur in the final bad-state diagram; the two minimal witnesses are not the same thing as all the coordinates that affect the verdict.

## Proof and exact replay

The first step is the same shared-source decision-diagram fold as in the [one-mark proof](https://github.com/eliottcassidy2000/math/blob/3e32352f42dbc4658a0f860a37405933c5a0bba8/research/weil_gilbreath_248_full_stepped_guard_exact_one_mark.md), now making both the 78 cold and the 31 hot choices binary. The inverted variable descriptions select actual values on the no-switch branch. Threshold every guard cell at four, then take the OR. Its diagram contains 45 nonterminal nodes, even though the graph used in folding and storing intermediate nodes has 10,997 nodes including terminal values.

For any node, calculate the inclusion-minimal flip sets of assignments reaching a bad terminal below it. On the no-switch branch they are the child sets; on the switched branch adjoin this node's address to each child set. Union these two collections, deleting supersets. This recurrence is exact even when the predicate is nonmonotone. At the root it yields exactly the two sets above. Every exact reference certificate must hit both, and hitting both guarantees the good verdict, since any bad assignment contains an inclusion-minimal one. This explains why probing single-hot perturbations alone would miss the only required extra mark.

The [two-axis quotient comparison](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/project11-two-axis-quotients-to-finite-mark-jointness.md) distinguishes separate reports from a shared witness. The [unsafe-subspace card](https://github.com/eliottcassidy2000/abstract-structures/blob/23814e0d7dac0fe4c1b88c6a191bf1c7571f37fa/abstract-concepts/unsafe-subspace-sharp-noisy-certificate.md) similarly requires the actual set of dangerous shared directions before pricing reads. The [higher-order guarded lift examples](https://github.com/eliottcassidy2000/math/blob/df781d275b5320339bb0c2c3444aa8ec1c29e50c/research/gilbreath_arbitrary_order_dyadic_lifts_hide_a_cap_break.md) allow arbitrarily many hidden interactions on synthetic boards; here one particular pair is the only minimal hot interaction under the tested orders. None establishes an infinite prime bound.

```js
const z=(function(){
const P=[];for(let x=191904001;x<=191919001;x+=2){let j=3;while(j*j<=x&&x%j)j+=2;if(j*j>x)P.push(x);}
const K=P.indexOf(191913031),lo=-70,hi=120;
let A=P.map((x,i)=>i?x-P[i-1]:0);
for(let t=2;t<=172;t++)for(let j=A.length-1;j>=t;j--)A[j]=Math.abs(A[j]-A[j-1]);
const raw=A.slice(K+lo,K+hi+1),max=Math.max(...raw),U=Array(max+1).fill(Infinity),L=[],R=[],unique=new Map, memo=new Map(),bool=new Map();
function mk(i,l,r){if(l===r)return l;const k=i+','+l+','+r;let a=unique.get(k);if(a!==undefined)return a;const x=U.length;if(x>1200000)throw Error('size limit');U.push(i);L[x]=l;R[x]=r;unique.set(k,x);return x;}
function op(a,b,mode){if(a>b)[a,b]=[b,a];if(a===b)return mode?a:0;if(b<=max)return mode?a|b:Math.abs(b-a);const m=mode?bool:memo,k=a+','+b;let q=m.get(k);if(q!==undefined)return q;const u=Math.min(U[a],U[b]);q=mk(u,op(U[a]===u?L[a]:a,U[b]===u?L[b]:b,mode),op(U[a]===u?R[a]:a,U[b]===u?R[b]:b,mode));m.set(k,q);return q;}
const mt=new Map();
function hot(a){if(a<=max)return +(a>4);if(mt.has(a))return mt.get(a);const q=mk(U[a],hot(L[a]),hot(R[a]));mt.set(a,q);return q;}
const cells=[];let row=raw.map((x,i)=>([0,4].includes(x)?mk(lo+i,x,4-x):x>4?mk(lo+i,x,x-4):x)), F=0,trace=[];
const G=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
for(let d=0;d<=63;d++){
 for(let j=lo+d+1;j<=hi;j++)if(d>=G(j)&&d<=Math.max(G(j),G(j-1))){
   cells.push([j,d]);const q=hot(row[j-lo]);if(q){F=op(F,q,true);trace.push([j,d,q]);}
 }
 for(let i=row.length-1;i>d;i--)row[i]=op(row[i-1],row[i],false);
}
const vars=new Set,seen=new Set();function visit(a){if(a<=max||seen.has(a))return;seen.add(a);vars.add(U[a]);visit(L[a]);visit(R[a]);}visit(F);
const V=[...vars].sort((a,b)=>a-b);
function assignment(bits){let a=F;while(a>max){const i=V.indexOf(U[a]);a=(bits>>BigInt(i)&1n)?R[a]:L[a];}return a;}
const singles=V.filter((_,i)=>assignment(1n<<BigInt(i)));
const witness=[];
if(V.length<=22){for(let i=1;i<2**V.length;i++){if(witness.some(x=>(x&i)===x))continue;if(assignment(BigInt(i)))witness.push(i);}}

const keys=new Map();
function minsets(a){if(a<=max)return a?[0n]:[];if(keys.has(a))return keys.get(a);const i=1n<<BigInt(V.indexOf(U[a]));const all=[...minsets(L[a]),...minsets(R[a]).map(x=>x|i)];let S=[];for(let x of all){if(S.some(y=>(y&x)===y))continue;S=S.filter(y=>(y&x)!==x);S.push(x);}keys.set(a,S);return S;}
const S=minsets(F), positions=m=>V.filter((x,i)=>((m>>BigInt(i))&1n)!==0n);
let best=100,sol=new Set,depth=0;
function go(H){let p=positions(H), l=p.length;if(l>best)return;const B=S.filter(x=>!(x&H));if(!B.length){if(l<best){sol.clear();best=l;}sol.add(p.join());return;}
 if(l===best)return;
 const q=B.reduce((a,b)=>positions(a).length<=positions(b).length?a:b);for(let j=0;j<V.length;j++)if((q>>BigInt(j))&1n)go(H|(1n<<BigInt(j)));
}go(0n);
return {nodes:U.length,live:seen.size,V,trace:trace.map(t=>t.slice(0,2)),hot:[16,17].map(x=>[x,raw[x-lo],P[K+x]]),witnessCells:(()=>{let a=raw.slice();for(let j of [16,17])a[j-lo]-=4;for(let d=0;d<63;d++)for(let i=a.length-1;i>d;i--)a[i]=Math.abs(a[i]-a[i-1]);return [32,34].map(j=>a[j-lo]);})(),counts:raw.filter(x=>x>4).length,S:S.map(positions),best,sol:[...sol]};
})();
if(z.nodes!==10997||z.live!==45||z.V.length!==28||z.counts!==31||
   JSON.stringify(z.S)!=="[[98],[16,17]]"||z.sol.sort().join(";")!=="16,98;17,98"||
   z.witnessCells.join()!=="8,8")throw Error(JSON.stringify(z));
console.log(z);
```
