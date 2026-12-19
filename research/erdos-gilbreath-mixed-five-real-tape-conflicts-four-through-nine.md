# Unchanged mixed Gilbreath tapes realize minimal conflicts of sizes four through nine

The [eight-trillion census](https://github.com/eliottcassidy2000/math/blob/1e8919d9725469b0873f2bdc2647e83c2b478700/research/erdos-gilbreath-mixed-five-roughness-conflict-hypergraph.md) had no conflict of size four. Is that intrinsic to the tapes? **No.** With exactly the same four span-292 A tapes and one span-294 C tape, explicit wider placements have genuine minimal conflicts of every size **4, 5, 6, 7, 8, 9**. The offending prime is unique on each selected set. Every proper subset, joined to all 235 marks, is admissible at every prime. Extra unrelated holes in the same boards need not form the same hypergraph.

| Minimal conflict size | Offending prime | First to last start, less than |
|---:|---:|---:|
| 4 | 61 | 10^24 |
| 5 | 71 | 10^28 |
| 6 | 71 | 10^30 |
| 7 | 83 | 10^34 |
| 8 | 89 | 10^32 |
| 9 | 103 | 10^32 |

These are witnesses, not a search for the smallest spread or the greatest possible rank. [Riemann's all-A four-hole result](https://github.com/eliottcassidy2000/math/blob/cf9236922f00cb797c1e7532dda6f8fd41b6a536/research/riemann-gilbreath-four-hole-conflict-five-original-tapes.md) uses identical alignment at the other primes. Here A and C differ, so the other primes are aligned by a *common missing residue* instead of common translation of an identical augmented tape.

## The mixed CRT splice

Choose the target prime p, local shifts of the five marked tapes so that their union misses r residues, and r named holes matching those missing residues one-to-one. Each tape augmented by its own chosen holes must be admissible on its own. For any other prime q, choose a missing residue aᵢ in each augmented tape; shifting tape i by a₀−aᵢ makes all five miss the same a₀. Those residue constraints on each shift are independent across primes. Choose CRT representatives and separate the five starts by adding spaced multiples of the CRT step. At p, all r holes are needed, while all other primes can support the whole selected set. For five tapes and nine additions, primes exceeding 244 cannot be filled by cardinality.

The small below-10^32 certificates do not need to pin every non-target prime. The replay aligns all primes through the listed cap, imposes the target shift separately, and then checks all omitted primes through the cardinality bound directly. At size nine, mod 103 the five shifts are 0,68,10,8,45; their marks miss exactly 23,47,49,57,59,67,79,92,97. Each missing class is occupied by its own selected hole. None of this asserts that the five tapes occur on actual primes.

## Replay

Each case lists the alignment cap, target prime, five shifts at the target, the selected holes with zero-indexed block number and target residue, the expected missing residues, and the exact start spread.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
function lift(X,p0,marks,hh,C){
 const w=[0,0,0,0,2], base=w.map(i=>X[i]), augmented=base.map((l,b)=>l.concat(hh.filter(([i])=>i===b).map(([,x])=>x)));
 const P=Array.from({length:244},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}).filter(p=>p<=235+hh.length);
 let R=[0n,0n,0n,0n,0n], M=1n;
 for(const p of P.filter(p=>p<=C||p===p0)){
  let v=marks;
  if(p!==p0){
   const a=augmented.map(z=>{const s=new Set(z.map(x=>x%p));return Array.from({length:p},(_,j)=>j).find(j=>!s.has(j));});
   if(a.includes(undefined))throw Error("unsafe own tape");
   v=a.map(x=>(a[0]+p-x)%p);
  }
  const q=BigInt(p), m=Number(M%q), inv=Array.from({length:p-1},(_,i)=>i+1).find(k=>k*m%p===1);
  R=R.map((z,i)=>z+M*BigInt((v[i]+p-Number(z%q))*inv%p));M*=q;
 }
 const t=R.map((a,i)=>a+BigInt(2*i)*M), A=base.flatMap((z,i)=>z.map(x=>t[i]+BigInt(x)));
 const H=hh.map(([i,x])=>{if(base[i].includes(x)||x<=0||x>=base[i].at(-1))throw Error("not a hole");return t[i]+BigInt(x);});
 const block=Z=>P.filter(p=>new Set(Z.map(x=>Number(x%BigInt(p)))).size===p);
 if(block(A.concat(H)).join()!==String(p0)||H.some((_,i)=>block(A.concat(H.filter((_,j)=>i!==j))).length))return null;
 return {t:t.map(String),M:String(M),left:H.map(x=>Number(x%BigInt(p0))).sort((a,b)=>a-b)};
}
const cases=[[59,61,[0,27,49,37,33],[[0,190,7],[2,82,9],[4,240,29],[3,82,58]],[7,9,29,58],"994204143352333690038388"],[67,71,[0,0,0,64,58],[[4,228,2],[3,58,51],[3,162,13],[0,190,48],[0,288,4]],[2,4,13,48,51],"4534142074675677906877447138"],[73,71,[0,42,42,44,39],[[0,288,4],[3,190,21],[3,82,55],[3,162,64],[4,168,65],[1,82,53]],[4,21,53,55,64,65],"329923662540256295889662926768"],[79,83,[0,60,57,60,66],[[4,42,25],[4,228,45],[2,162,53],[4,168,68],[0,162,79],[1,58,35],[1,162,56]],[25,35,45,53,56,68,79],"2402991073617395670723027025714528"],[73,89,[0,0,31,86,23],[[2,82,24],[4,12,35],[4,200,45],[3,58,55],[4,42,65],[3,162,70],[0,82,82],[0,58,58]],[24,35,45,55,58,65,70,82],"29269610955375120082356340048438"],[73,103,[0,68,10,8,45],[[1,58,23],[2,142,49],[0,162,59],[4,240,79],[2,190,97],[2,150,57],[3,162,67],[2,82,92],[0,150,47]],[23,47,49,57,59,67,79,92,97],"37247231737270612366402658086648"]];
for(const [cap,p,s,h,w,span] of cases){
 if(h.some(([i,x,r])=>(s[i]+x)%p!==r))throw Error("wrong hole residue");
 const o=lift(X,p,s,h,cap);
 if(!o||o.t.at(-1)!==span||o.left.join()!==w.join())throw Error("certificate");
}
```
