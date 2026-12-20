# The cheapest and second-cheapest fixed-start guard periods

On six actual consecutive-prime windows, require every skipped odd integer to remain certified composite after one of the chosen odd-prime divisibility reports is erased. A bank B has *named modular period* 2 times the product of the primes in B, with parity retained. Among all valid banks the minimum and runner-up periods are unique. All six minima also optimize bank size and largest prime. In the nine-run starting at 591,027,781,433 the runner-up simply replaces **53 by 59**, changing neither the size (39) nor the cutoff (84,432,540,217).

## Fixed-start exchange theorem

Factor each actual skipped odd address. Split prime reporters into shared ones (occurring at more than one hole) and private ones (occurring at exactly one). For each subset S of the shared reporters, the required private count at hole h is d(h)=max(0,2−|S∩F(h)|). Discard S if any hole has fewer than d(h) private options. Otherwise the least product chooses the first d(h) private primes independently at each hole. Its cutoff and cardinality are individually smallest within this S. For the runner-up with this same S, the only candidates are:
1. At one hole of positive d, replace its d-th private prime by the next private prime there.
2. Add the least unused private prime, if one exists.

To see exhaustiveness, a larger private subset can delete primes to reach the prescribed cardinalities, so either it contains the minimum bank or it is more expensive than a different prescribed-cardinality bank. Among prescribed-cardinality banks, the cheapest change at a given hole is the last-to-next replacement, and changing a second hole strictly raises the product again. This also handles equal cutoff or cardinality: prime products cannot tie between distinct banks. Every residue coordinate in the *named record* has its own prime period even when a pooled answer might be less informative. The factor 2 never changes the ranking.

This combines the [fixed-start private-reporter ledger](https://github.com/eliottcassidy2000/math/blob/37a66737df9fbd10eed4e5eae6b93818ac8ee94f/research/weil-gilbreath-actual-guard-cutoff-versus-unresolved-holes.md), [before-saturation free-phase period objective](https://github.com/eliottcassidy2000/abstract-structures/blob/3ac2ff042018955eb5dc9bfd638ec6cd11699ad2/abstract-concepts/gilbreath-robust-guard-periods-before-saturation.md), and [atlas C18's distinction between legal banks and mixed choices](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The free-phase objective can start from an entire block of first primes; here a prime is only usable at holes it actually divides. Taking the best private exchange after conditioning on the common shared bank avoids mixing locally cheap but incompatible guards. This finite optimization does not bound long runs on actual primes.

| Start | Min bank size | Min cutoff | Removed → added in global runner-up | Exact period ratio |
|---:|---:|---:|---:|---:|
| 456792191 | 34 | 152264093 | 2659 → 4643 | 4643/2659 |
| 4771759919 | 35 | 1590586663 | 39409 → 40361 | 40361/39409 |
| 591027781433 | 39 | 84432540217 | 53 → 59 | 59/53 |
| 1311466727 | 30 | 145718527 | 131 → 139 | 139/131 |
| 5658477233 | 26 | 1131695447 | 67 → 179 | 179/67 |
| 4034348767 | 26 | 1344782927 | 17 → 43 | 43/17 |

The code prints exact banks and complete integer periods. It certifies every marked and skipped odd address, replays coverage of each candidate, and uses BigInt for the objective.

```js
function certificates(H,Q){
 const P=[...new Set(Q.flat())].sort((a,b)=>a-b);
 const S=P.filter(p=>Q.filter(x=>x.includes(p)).length>1);
 const slots=Q.map(x=>x.filter(p=>!S.includes(p)));
 const coverage=(bank)=>Q.every(x=>x.filter(p=>bank.includes(p)).length>=2);
 const factor=bank=>bank.reduce((v,p)=>v*BigInt(p),2n);
 const global=[];let counts=Infinity,cutoff=Infinity,Bi=null;const two=[];
 function push(bank){bank.sort((a,b)=>a-b);if(!coverage(bank))throw Error("bank");const v=factor(bank);if(two.some(x=>x.v===v))return;two.push({bank,v});two.sort((a,b)=>a.v<b.v?-1:1);if(two.length>2)two.pop();}
 for(let mask=0;mask<2**S.length;mask++){
  const s=S.filter((p,j)=>(mask>>j)&1);
  const k=Q.map(L=>Math.max(0,2-L.filter(p=>s.includes(p)).length));
  if(k.some((v,j)=>v>slots[j].length))continue;
  const bank=[...s,...slots.flatMap((t,j)=>t.slice(0,k[j]))];const bset=new Set(bank);
  counts=Math.min(counts,bank.length);cutoff=Math.min(cutoff,Math.max(...bank));push(bank.slice());
  for(let i=0;i<H.length;i++)if(k[i]&&k[i]<slots[i].length){
   const x=slots[i][k[i]-1],y=slots[i][k[i]];push([...bank.filter(p=>p!==x),y]);
  }
  const spare=P.find(p=>!bset.has(p)&&!S.includes(p));if(spare!==undefined)push([...bank,spare]);
 }
 return {counts,cutoff,two:two.map(r=>({bank:r.bank,v:String(r.v)}))};
}
const A=[[456792191,"45154515673"],[4771759919,"64272427246"],[591027781433,"765154515673"],[1311466727,"373215181518"],[5658477233,"345154515"],[4034348767,"515451545"]];
function frontier(n,w){
 const Z=[0];for(let x of w)Z.push(Z.at(-1)+2*+x);const H=Array.from({length:Z.at(-1)/2-1},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
 const f=v=>{const F=[];for(let d=3;d*d<=v;d+=2)if(v%d===0){F.push(d);do v/=d;while(v%d===0);}if(v>1)F.push(v);return F;};
 if(Z.some(h=>f(n+h).join()!=String(n+h)))throw Error("marked composite");
 const Q=H.map(h=>f(n+h));if(Q.some((L,i)=>L.includes(n+H[i])))throw Error("unmarked prime");
 return {n,...certificates(H,Q)};
}
const R=A.map(x=>frontier(...x));
const expected=[[34,152264093,2659,4643],[35,1590586663,39409,40361],[39,84432540217,53,59],[30,145718527,131,139],[26,1131695447,67,179],[26,1344782927,17,43]];
for(let i=0;i<R.length;i++){
 const q=R[i], [a,b]=q.two.map(x=>x.bank), x=a.filter(p=>!b.includes(p)),y=b.filter(p=>!a.includes(p));
 if(a.length!==q.counts||a.at(-1)!==q.cutoff||b.length!==q.counts||b.at(-1)!==q.cutoff||
    String([q.counts,q.cutoff,...x,...y])!==String(expected[i]))throw Error("frontier");
}
console.log(JSON.stringify(R,null,2));
```
