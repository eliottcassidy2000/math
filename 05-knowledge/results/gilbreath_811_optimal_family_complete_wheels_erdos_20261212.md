# Exact complete-wheel minima for the 1,780 optimal 811-site descendants

**Finite exact, December 12, 2026.** The [1,780 maximizing subsets of the named 819-site parent](https://github.com/eliottcassidy2000/math/commit/c29369c706e4173c42b8654329b84d861681c8ce) need only four different minimum gap-wheel cutoffs. The minimum is over **all legal choices**, not just ones that preserve the old 191# residue. Keeping that old residue nevertheless attains every minimum. These are 811-site admissible patterns, not actual prime runs.

| Minimum prime cutoff | Marked subsets | With original left endpoint deleted | Complete lifts at the minimum, per subset, fixing 191# |
|---:|---:|---:|---:|
| 227 | 12 | 8 | 1 |
| 229 | 280 | 168 | 1 |
| 233 | 232 | 0 | 1 |
| 239 | 1,256 | 0 | 3 |

A complete gap wheel means one forbidden residue class at each prime up to the cutoff, no marked site in any forbidden class, and every unmarked **interior** site in at least one forbidden class. Different CRT residues with the same marked pattern are counted separately in the last column. This is not a count of lifts with the 191# phase free.

## Exact reduction to at most eight gaps

Let X be the 819 wheel-coprime positions of the fixed parent, Y the 811 marks, and D=X\Y. Use physical offsets relative to the original parent throughout. Only the offsets of D strictly between the first and last mark need to be covered; call that set I. All the other unmarked interior offsets are already covered by the original 191# phase.

For every subset in the family and every prime p≤191, each position of I is congruent to a mark of Y modulo p. The replay verifies that incidence fact directly. Thus **no legal choice at any of those primes can hit I**, even when changing old phases is allowed. For a candidate cutoff, the upper and lower problems now coincide:

- **Lower.** Even unrestricted wheels must cover I using later primes. A later prime can select at most one legal class.
- **Upper.** If the later primes cover I, keep the original 191# phase. It handles all the other interior positions, and the Chinese remainder theorem glues the later choices to it.

At each late prime record each legal phase's subset of I as a bit mask. Starting at 0, transition by bitwise union with one such mask. A cutoff works exactly when the all-covered state is reachable. Keeping a multiplicity per state counts literal phase choices and one predecessor per state reconstructs a positive wheel. This is a marked transfer matrix on at most 256 states, with Boolean multiplication for feasibility or nonnegative-integer multiplication for counts. A mod-two cancellation is **not** a rejection test.

## The single exceptional late menu

At 193,197,199,211,223,227,229 and 239 the legal phase is unique for every member of this family. Thus the first tests need only a deterministic union. There are 12 complete at 227 and 292 complete by 229. The other 1,488 have exactly one interior hole after 229. At 233 the legal phase menu can close solely offsets **1668** (176 subsets) or **2186** (56 subsets). All remaining subsets close at 239. The prime 241 can be saturated on the parent yet is never needed for this interior completion.

Keeping the old prefix and using cutoff 239 gives **5,600** marked-subset/address pairs: 1,520 patterns have three addresses and 260 have four. The multiplicity comes solely from the optional residue choices at 233. These addresses are neither proof of primality nor an assertion that all other prefix choices have been enumerated.

The literal exchange between deleting 1752 and deleting 3698 preserves the minimum cutoff for every one of the 890 pairs. Removing the endpoint matters more than this exchange. Requiring the old offset 0 to be composite after it has ceased to be an interior position would artificially put all 176 endpoint-deleted subsets at 239, rather than eight at 227 and 168 at 229.

## Archive transfers

- [June twin-prime Goldbach six-wheel](https://github.com/eliottcassidy2000/math/commit/cbcd3b28269d80834c172c749ec9276560c78d80): the residue wheel explains how the finite exceptions can group, not whether the observed list is complete. Here minimality comes from an exhaustive mask transition over the specified family, not from seeing a cutoff pattern.
- [October bounded Collatz join portfolios](https://github.com/eliottcassidy2000/math/commit/891b06770068944e5dee71f1b4cc4f60c80125f4): the obstruction is a whole arithmetic cell for a restricted portfolio, and a deeper valid rule can escape it. The analogous scope distinction here is fixed old phase versus all phases; direct residue incidence proves that relaxing the prefix genuinely cannot repair the missing gaps.
- [November Moore slotwise transport](https://github.com/eliottcassidy2000/math/commit/0c56cbd324a85b1a9fefc8f6424afa475a35ed02): block-level counts underestimate a marked transport obstruction. We likewise retain which physical gap each residue covers, not merely how many it covers.

## Replay

Generate the input with `./wheel local > masks.txt` from the [earlier exhaustive subset census](https://github.com/eliottcassidy2000/math/commit/c29369c706e4173c42b8654329b84d861681c8ce). The replay checks its SHA-256, gives the exact cutoff and address counts, and reconstructs and directly checks a literal full-span CRT wheel in each of the four classes. Run `node complete.js masks.txt`.

```js
const fs=require('node:fs'),crypto=require('node:crypto');
function need(a,m){if(!a)throw Error(m);}
const raw=fs.readFileSync(process.argv[2],'utf8');
need(crypto.createHash('sha256').update(raw).digest('hex')==='b67fc770dcebe952183fa18c21a9b4f6f3e698bc5e2cf4163d8e3a963790b2b8','input digest');
const family=raw.trimEnd().split('\n').map(s=>s.split(',').filter(Boolean).map(Number));
const P=[];for(let p=2;p<=239;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
const b=831224285615340386790384914611840142337559895880676031225963334114548636291n;
const small=P.filter(p=>p<=191).map(BigInt),large=P.filter(p=>p>191);
const M=small.reduce((a,p)=>a*p,1n);
const X=[];for(let i=0;i<=6908;i++)if(small.every(p=>(b+BigInt(i))%p!==0n))X.push(i);
need(X.length===819,'parent');
const hist={},waysMin={},all239={},byEnd={},witness={},cutoffs=new Map();
let early0=0,after229=0,gaps233={},total=0n;
const bump=(m,k)=>m[k]=(m[k]??0)+1;
for(const D of family){
 const Y=X.filter(x=>!D.includes(x)),I=D.filter(x=>x>Y[0]&&x<Y.at(-1)); 
 need(D.length===8&&Y.length===811&&Y.every((x,i)=>!i||x-Y[i-1]<=18),'bad marked sets');
 const full=(1<<I.length)-1;
 for(const p of P.filter(p=>p<=191)){
  const have=new Set(Y.map(x=>x%p));
  need(I.every(x=>have.has(x%p)),'small phase could cover a deleted site');
 }
 let count=Array(full+1).fill(0n),paths=Array(full+1);count[0]=1n;paths[0]=[];
 let first=0, trace, free233=0;
 for(const p of large){
  const have=new Set(Y.map(x=>x%p)), masks=Array(p).fill(0);
  I.forEach((x,i)=>masks[x%p]|=1<<i);
  const choices=[];for(let a=0;a<p;a++)if(!have.has(a))choices.push(a);
  need(choices.length&& (p===233||choices.length===1),'upper phase');
  if(p===233){
   free233=choices.length;
   const q=count.findIndex(x=>x>0n),left=I.filter((x,i)=>!(q>>i&1));
   if(!first&&choices.some(a=>(q|masks[a])===full)){need(left.length===1,'233 deficit');bump(gaps233,left[0]);}
  }
  const R=Array(full+1).fill(0n), tr=Array(full+1);
  for(const a of choices)for(let u=0;u<=full;u++)if(count[u]){
   const w=u|masks[a];R[w]+=count[u];tr[w]??=[...paths[u],a];
  }
  count=R;paths=tr;
  if(p===227&&count[full])early0++;
  if(p===229){const q=count.findIndex(x=>x>0n);need(count.filter(x=>x>0n).length===1,'229 nonunique');if(q!==full){need(I.filter((x,i)=>!(q>>i&1)).length===1,'229 deficit');after229++;}}
  if(!first&&count[full]){first=p;trace=paths[full];bump(waysMin,p+':'+String(count[full]));}
 }
 need(first&&count[full]===BigInt(free233),'missing final coverage');
 total+=count[full];bump(hist,first);bump(all239,String(count[full]));bump(byEnd,(D.includes(0)?'drop':'keep')+':'+first);
 cutoffs.set(D.join(','),first);
 if(!witness[first]){
  let a=b,W=M;
  for(let i=0;i<trace.length;i++){const p=BigInt(large[i]);while((a+BigInt(trace[i]))%p)a+=W;W*=p;}
  const mark=new Set(Y),pv=P.filter(p=>p<=first).map(BigInt);
  for(let j=Y[0];j<=Y.at(-1);j++)need(pv.every(p=>(a+BigInt(j))%p!==0n)===mark.has(j),'physical CRT witness');
  witness[first]={start:(a+BigInt(Y[0])).toString(),modulus:W.toString(),left:Y[0]};
 }
}
for(const D of family){
 const E=D.map(x=>x===1752?3698:x===3698?1752:x).sort((a,b)=>a-b);
 need(cutoffs.get(D.join(','))===cutoffs.get(E.join(',')),'exchange cutoff');
}
need(JSON.stringify(hist)==='{"227":12,"229":280,"233":232,"239":1256}','cutoff distribution');
need(total===5600n&&early0===12&&after229===1488,'address or deficit totals');
need(waysMin['227:1']===12&&waysMin['229:1']===280&&waysMin['233:1']===232&&waysMin['239:3']===1256,'first address counts');
console.log({hist,waysMin,all239,byEnd,early0,after229,gaps233,total:String(total),witness});
```
