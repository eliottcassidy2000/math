# Cap-seven adjacency guards have exact cutoffs from 23 to 43

The [cap-eleven adjacency guard](https://github.com/eliottcassidy2000/abstract-structures/blob/ff7a9f6072ca35db2a542006ebb4ec8cf445dbbc/abstract-concepts/gilbreath-cap-eleven-small-prime-adjacency-guard.md) asks how small the largest prime can be in a certificate that forces every unmarked site composite while leaving every marked site admissible. On the smaller cap-seven catalog this question can be solved exactly for **every** word at lengths 9 through 14, not just the largest word. Here length counts positive third differences of the half-gap row (equivalently transitions of the second-difference row).

| Length | Number of distinct words | Number by least sufficient guard prime |
|---:|---:|:---|
| 9 | 12 | 23: 2; 29: 2; 31: 6; 37: 2 |
| 10 | 7 | 31: 1; 37: 6 |
| 11 | 4 | 37: 2; 41: 2 |
| 12 | 3 | 41: 2; 43: 1 |
| 13 | 2 | 43: 2 |
| 14 | 1 | 43: 1 |

The two words at length nine needing 37 are a reversal pair. One is `765154515673`, the [actual nine-run at 591027781433](https://github.com/eliottcassidy2000/math/blob/24325d1e24600a50cd68a1d53ec9d809c9a7df1a/research/euler-gilbreath-cap-seven-nine-at-trillion.js). Every skipped address can be guarded **in isolation** with a prime at most 13, yet no common CRT phase using primes through 31 does the whole job. The actual prime witness is not one of the small-factor phases: its skipped address +6 has least prime divisor 334177, the largest least divisor among its 43 skipped odd addresses. Exact trial division gives this number. Thus the optimum over phases, the pointwise maximum of the cheapest single-address guards, and the realized optimum at a particular start are three different statistics.

## Proof and replay

The words are those of the 1155-wheel graph: keep the last three half-gaps and current half-residue; each successor maintains the second-difference residue modulo three and changes its actual magnitude. Keep all three residue lanes. The [actual cap-seven replay](https://github.com/eliottcassidy2000/math/blob/24325d1e24600a50cd68a1d53ec9d809c9a7df1a/research/euler-gilbreath-cap-seven-nine-at-trillion.js) has the independent depth-first catalog. Every listed word is admissible at all primes (test through the number of marks, beyond which it is automatic).

For an odd prime p use one residue class of offsets not meeting the marks. Picking that class corresponds by CRT to one start phase modulo p. Recurse on an uncovered hole, trying each eligible residue class containing it whose prime has not yet been spent. Conversely every valid cover assigns one of those classes to the chosen hole, so this branching loses no covers. A returned list is directly checkable, and an exhausted search proves impossibility. A prime not spent can use any residue avoiding the marked set. This is the same colored hole-cover model as at cap eleven, but easy enough here to find every exact cutoff. No admissible phase gives an unconditional prime occurrence.

```js
const P=Array.from({length:310},(_,p)=>p).filter(p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d));
function guards(w){
 const Z=[0];for(const c of w)Z.push(Z.at(-1)+2*Number(c));
 const H=Z.at(-1), B=Array.from({length:H/2-1},(_,j)=>2*j+2).filter(b=>!Z.includes(b));
 const table=P.map(p=>{const R=new Set(Z.map(b=>b%p));return [p,Array.from(new Set(B.map(b=>b%p))).filter(r=>!R.has(r)).map(r=>[r,B.reduce((s,b,i)=>b%p===r?s|1n<<BigInt(i):s,0n)])];});
 const A=table.flatMap(([p,S])=>S.map(([r,m])=>[p,r,m,1n<<BigInt(P.indexOf(p))]));
 const sel=B.map((_,i)=>A.filter(([p,r,m])=>m>>BigInt(i)&1n));
 const all=(1n<<BigInt(B.length))-1n;
 function solve(t){
  const Q=sel.map(S=>S.filter(([p])=>p<=t)), dead=new Set();
  function go(x,u){
   if(!x)return [];
   let h=String(x)+":"+String(u);if(dead.has(h))return null;
   let best=null;
   for(let i=0;i<B.length;i++)if((x>>BigInt(i))&1n){
    const q=Q[i].filter(([p,r,m,b])=>!(b&u));
    if(!q.length){dead.add(h);return null;}
    if(best===null||q.length<best.length)best=q;
   }
   for(const [p,r,m,b] of best){const Y=go(x&~m,u|b);if(Y!==null)return [[p,r],...Y];}
   dead.add(h);return null;
  }
  return go(all,0n);
 }
 let lo=-1,hi=P.length-1;if(solve(P[hi])===null)throw Error('increase ceiling');
 while(hi-lo>1){let mid=(lo+hi)>>1;if(solve(P[mid])===null)lo=mid;else hi=mid;}
 return {w,B:B.length,span:H,cutoff:P[hi],obs:Math.max(...sel.map(S=>S[0][0])),cert:solve(P[hi])};
}
const W={"9":[["376515451545",31],["376515451567",37],["765154515451",31],["765154515673",37],["651545154515",31],["515451545156",31],["154515451567",31],["545154515673",31],["724272427242",23],["724272427246",29],["242724272427",23],["642724272427",29]],"10":[["3765154515451",37],["3765154515673",37],["7651545154515",37],["6515451545156",37],["5154515451567",37],["1545154515673",37],["7242724272427",31]],"11":[["37651545154515",37],["76515451545156",41],["65154515451567",41],["51545154515673",37]],"12":[["376515451545156",41],["765154515451567",43],["651545154515673",41]],"13":[["3765154515451567",43],["7651545154515673",43]],"14":[["37651545154515673",43]]};
for(const [L,Q] of Object.entries(W)){
  for(const [w,p] of Q) if(guards(w).cutoff!==p)throw Error(w);
  console.log(L,Q.length);
}
```
