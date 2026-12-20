# The 96 cap-seven guards are connected only with four simultaneous phase changes

[Neményi's sharp guard cutoffs](https://github.com/eliottcassidy2000/math/blob/3feae4688be214d1690e5ca62de678b0bd87ce4d/research/nemenyi-gilbreath-cap-seven-nine-residue-guard-frontier.md) and [Erdős's independent census](https://github.com/eliottcassidy2000/math/commit/fe832e901e46fc03ecc4e1abc77b1a5cd558006a) give 96 complete guard phases through 37 for the cap-seven nine-transition word `765154515673`. [Shannon's wider catalogue](https://github.com/eliottcassidy2000/math/commit/7fd1cb3eb35e19ae22064941457d76fd53ad6d0e) independently matches the counts. [Erdős also obtained the same reconfiguration threshold independently](https://github.com/eliottcassidy2000/math/blob/fcc1e08dc5f576702700743c2564fcac08451d82/research/erdos-gilbreath-cap-seven-guard-reconfiguration.md). The actual-start distance profile here is a separate comparison. This note separates the **exchange geometry of those phases** from their costs and densities.

A vertex is one guarded start residue modulo 7,420,738,134,810. An edge at threshold k permits changing at most k prime-coordinate residues together; the whole new phase must still guard all 43 holes. The exact thresholds are:

| Changes allowed | Edges | Connected component sizes |
|---:|---:|---|
| 1 | 0 | 96 singletons |
| 2 | 117 | 1, 1, 2, 2, 2, 2, 4, 5, 5, 7, 19, 20, 26 |
| 3 | 272 | 9, 87 |
| 4 | 561 | 96 |

There are 15 four-coordinate edges between the two components at threshold three. For instance 4,813,822,897,733 and 4,654,028,454,353 differ at exactly primes 7, 19, 23, 31. A single-coordinate edge is impossible for a reason that transfers: every successful guard at this cutoff needs every odd prime, so each prime covers at least one hole left bare by all the others. Two distinct phases of that prime cover disjoint sets of holes; changing only that prime uncovers its private hole. This explains the isolated vertices but not the higher component split, which is computed exactly.

## Getting from the actual hit to a cheap guard

Compare with the actual consecutive start 591,027,781,433. Of the 96 guard phases, the numbers at Hamming distances 6, 7, 8, 9 are respectively 16, 32, 38, 10. Every distance-six phase changes primes 17, 23, and 37. In the integer metric the unique nearest guarded representative is 596,098,113,593, a displacement of +5,070,332,160; it changes eight prime coordinates. Thus closest in the integer line and cheapest in number of phase edits have different answers. None of these claims says the nearest representative is an actual prime hit; [Cauchy's finite veto bank](https://github.com/eliottcassidy2000/math/commit/07f407c9e60c0033b603cfd3ec9ad106c874d966) in fact excludes every guarded representative below a trillion for this shape.

## Exact recurrence and replay

For each selected-offset-safe residue of each prime, form the bit mask of the holes it blocks. Group equal masks, remembering their residue multiplicities. With the primes in fixed order, the recurrence for a residual hole mask U sums, over all masks m at the next prime, the multiplicity of m times the answer for U minus m. Termination with empty U multiplies the counts of all remaining safe residues; an uncovered bit absent from the suffix union, or a residual cardinality above the sum of the remaining maximum mask sizes, proves zero. This counts assignments, not branching histories, so there is no duplication. For the named word, expand every successful branch, compose its exact CRT representative and directly recheck all marked and skipped residues. Compare intrinsically named residues to form the graph.

The twelve words are independently counted at their first cutoff and through 37. The graph and actual-start distance use only the named shape. These are exact statements about guard phases on a finite tape, not a new actual attainment or height bound.

```js
function stats(w,K,origin=591027781433) {
 const z=[0]; for(const ch of w)z.push(z.at(-1)+2*+ch);
 const S=z.at(-1),holes=Array.from({length:S/2-1},(_,i)=>2*i+2).filter(x=>!z.includes(x));
 const ps=[2,3,5,7,11,13,17,19,23,29,31,37].filter(p=>p<=K);
 const rules=ps.map(p=>[p,Array.from({length:p},(_,r)=>r).filter(r=>z.every(a=>(a+r)%p!==0)).map(r=>[r,holes.reduce((m,a,i)=>(a+r)%p===0?m|(1n<<BigInt(i)):m,0n)])]);
 const pre=[1],inv=[];for(const [p] of rules){let u=1;while(pre.at(-1)*u%p!==1)u++;inv.push(u);pre.push(pre.at(-1)*p);}
 if(!Number.isSafeInteger(pre.at(-1)))throw Error("modulus");
 const groups=rules.map(([p,a])=>{const g=new Map();for(const [r,m] of a){if(!g.has(m))g.set(m,[]);g.get(m).push(r);}return [...g];});
 const n=groups.length, all=(1n<<BigInt(holes.length))-1n,U=Array(n+1).fill(0n),cap=Array(n+1).fill(0);
 const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
 for(let i=n-1;i>=0;i--){U[i]=U[i+1]|groups[i].reduce((a,[m])=>a|m,0n);cap[i]=cap[i+1]+Math.max(...groups[i].map(([m])=>pop(m)));}
 const memo=groups.map(()=>new Map());
 function solve(i,d) {
  if(d===0n){let p=1;for(let j=i;j<n;j++)p*=rules[j][1].length;return p;}
  if(i===n||(d&~U[i])!==0n||pop(d)>cap[i])return 0;
  if(memo[i].has(d))return memo[i].get(d);
  let c=0;for(const [m,r] of groups[i])c+=r.length*solve(i+1,d&~m);
  memo[i].set(d,c);return c;
 }
 const count=solve(0,all),total=rules.reduce((a,[,r])=>a*r.length,1);
 const data={w,K,span:S,holes:holes.length,total,count,modulus:pre.at(-1)};
 if(w!=="765154515673"||count===0)return data;
 const distances={},changeFreq=Array(n).fill(0), mins={h:Infinity,crt:Infinity},targets=[];
 let verified=0;const pos=(x,p)=>(x%p+p)%p;
 function list(i,d,r,h,changes) {
  if(i===n){if(d)throw Error("bad");
   verified++;
   if(!z.every(a=>ps.every(p=>(r+a)%p!==0))||!holes.every(a=>ps.some(p=>(r+a)%p===0)))throw Error("direct check");
   distances[h]=(distances[h]??0)+1;
   for(const j of changes)changeFreq[j]++;
   const fwd=pos(r-origin,pre.at(-1)),gap=Math.min(fwd,pre.at(-1)-fwd);
   if(h<mins.h){mins.h=h;mins.num=0;}if(h===mins.h)mins.num++;
   if(gap<mins.crt){mins.crt=gap;mins.closest=r;mins.nearH=h;}
   targets.push([r,h,changes.map(j=>ps[j])]);return;
  }
  for(const [m,rr] of groups[i]){
   const next=d&~m;if(!solve(i+1,next))continue;
   for(const a of rr){const p=ps[i],c=a!==origin%p;
    const t=r+pre[i]*pos((a-r)*inv[i],p);
    list(i+1,next,t,h+Number(c),c?[...changes,i]:changes);}
  }
 }
 list(0,all,0,0,[]);
 if(verified!==count)throw Error("count mismatch");
 return {...data,distances,changeFreq,mins, targets:targets.length<=1000?targets:targets.filter(x=>x[1]===mins.h).slice(0,100)};
}
function graphAudit(roots) {
 const ps=[2,3,5,7,11,13,17,19,23,29,31,37], pairs={},round=[];
 const dist=(a,b)=>ps.filter(p=>a%p!==b%p).length;
 for(let i=0;i<roots.length;i++)for(let j=i+1;j<roots.length;j++){const d=dist(roots[i],roots[j]);pairs[d]=(pairs[d]??0)+1;}
 for(let k=1;k<=4;k++){const par=roots.map((_,i)=>i);const ff=i=>i===par[i]?i:(par[i]=ff(par[i]));let num=0;
 for(let i=0;i<roots.length;i++)for(let j=i+1;j<roots.length;j++)if(dist(roots[i],roots[j])<=k){par[ff(i)]=ff(j);num++;}
 const ct={};for(let i=0;i<roots.length;i++){const a=ff(i);ct[a]=(ct[a]??0)+1;}round.push([k,num,Object.values(ct).sort((a,b)=>a-b)]);}
 return {pairs,round};
}
const words=["376515451545","376515451567","765154515451","765154515673","651545154515","515451545156","154515451567","545154515673","724272427242","724272427246","242724272427","642724272427"];
const cutoffs=[31,37,31,37,31,31,31,31,23,29,23,29];
const expected=[["376515451545",31,1,177],["376515451567",37,96,96],["765154515451",31,4,351],["765154515673",37,96,96],["651545154515",31,52,4406],["515451545156",31,52,4406],["154515451567",31,4,351],["545154515673",31,1,177],["724272427242",23,2,110478],["724272427246",29,5,10760],["242724272427",23,2,110478],["642724272427",29,5,10760]];
const out=words.map((w,i)=>[w,cutoffs[i],stats(w,cutoffs[i]).count,stats(w,37).count]);
if(JSON.stringify(out)!==JSON.stringify(expected))throw Error("phase counts");
const s=stats("765154515673",37), g=graphAudit(s.targets.map(x=>x[0]));
if(JSON.stringify(s.distances)!=='{"6":16,"7":32,"8":38,"9":10}'||
   s.mins.closest!==596098113593||s.mins.crt!==5070332160||s.mins.nearH!==8)
 throw Error("distance");
if(JSON.stringify(g.round.map(x=>[x[0],x[1],x[2].length]))!==
   '[[1,0,96],[2,117,13],[3,272,2],[4,561,1]]')throw Error("exchange graph");
console.log(out,s.mins,g);
```
