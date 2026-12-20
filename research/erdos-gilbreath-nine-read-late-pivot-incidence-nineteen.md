# A nine-read two-lie policy would spend at least 19 raw incidences

The [forced seventh pivot](https://github.com/eliottcassidy2000/abstract-structures/blob/267055f8156ab12e911cb5ec02b78b4c251c8255/abstract-concepts/gilbreath-pascal-nine-read-forced-last-hamming-pivot.md) gives a concrete local test for a hypothetical nine-read adaptive certificate on the recorded plateau. Force the first six answers to agree, then disagree at the seventh. The seven queries on this path must have been an honest distance-three bank, and both repairs must give a truthful disagreement on every bad tape still compatible with that transcript. **The sharp total raw incidence for this branch alone is 19.** This is a necessary bound on a nine-read policy, not a construction for earlier disagreement branches.

For the upper example, list raw masks with the least significant bit at site 1. The first six masks are 3, 12, 10, 5, 2055, 2056; the pivot is 2049. The two fresh repairs are 2048 and 2064, of costs one and two. The seven opening masks cost 16. Every weight-at-most-three toggle tape is at distance at least three from the opening's all-agreement transcript. For precisely the bad tapes at distance three with a pivot discrepancy, both repairs disagree truthfully. This valid branch uses only six raw sites, 1,2,3,4,5,12.

## Completeness of the lower bound

On the first seven honest queries, if a bad tape differs at at most two points, it can mimic all seven reports and then tell the truth for the last two. The good reference could imitate those last two replies with its two lies, so a valid policy cannot allow that tape. The 15 nonzero pure deletions then force the [7,4,3] Hamming restriction. Up to report permutation there are 120 ordered bases for the anchored columns, enumerated by their ordered words' weight signatures as in the [fixed raw-incidence search](https://github.com/eliottcassidy2000/math/blob/1b823cb72c074b02bb54f72ca645ebd487597eeb/research/erdos-gilbreath-hamming-bank-minimum-raw-incidence.md). For the outside columns the one-outsider necessary test is enough to enumerate candidates; full distance three is rechecked against all 299 bad words.

Any branch beating 19 has opening cost at most 16, since both repairs are nonempty. The audit includes cost 17 as well. At a pivot with one disagreement, only bad words with truthful distance three including that pivot survive, and they have already spent both lies. Rejecting any such word in two further reports requires two disagreements, because the reference already spent one lie and can still simulate either single disagreement. Thus both fresh queries must be odd on each surviving raw displacement, independent of earlier feedback. Sort masks by weight and take the two lightest fresh ones passing the test. The lower-triangular Pascal map is applied to the displacement, not to the query. The sum of the two cheapest repairs and opening cost is never below 19.

```js
const pop=new Uint8Array(128);for(let i=1;i<128;i++)pop[i]=pop[i>>1]+(i&1);
const C=Array.from({length:128},(_,x)=>x).filter(x=>{let s=0;for(let j=1;j<=7;j++)if(x>>(j-1)&1)s^=j;return !s});
const indices=[1,2,3,11], unions=Array.from({length:12},(_,i)=>Array.from({length:12},(_,j)=>j).filter(j=>j>i&&(j&i)===i));
const raw=(x)=>{let y=0;for(let i=0;i<12;i++)for(let j=i;;j=(j-1)&i){y^=(x>>j&1)<<i;if(!j)break;}return y;};
const wt=x=>pop[x&127]+pop[x>>7], allBad=Array.from({length:4096},(_,i)=>i).filter(x=>wt(x)<4), rawBad=allBad.map(x=>raw(x^2062));
const qm=Array.from({length:4095},(_,i)=>i+1).sort((a,b)=>wt(a)-wt(b));
let seen=new Set, stats={},solutions={},best=17,nodes=0,min=19,sol=null,passed=0;const V=new Uint8Array(12), R=new Uint8Array(12), mask=new Uint16Array(7);let cap=12;
for(const a of C.slice(1))for(const b of C.slice(1))if(b!=a)for(const c of C.slice(1))if(![a,b,a^b].includes(c))for(const d of C.slice(1)){let z=[0,a,b,a^b,c,a^c,b^c,a^b^c];if(z.includes(d))continue;let W=z.concat(z.map(x=>x^d)),sig=W.map(x=>pop[x]).join('');if(seen.has(sig))continue;seen.add(sig);const A=[a,b,c,d];let extras=Array.from({length:128},(_,x)=>x).filter(v=>W.every((w,i)=>pop[i]<2||pop[w^v]>=3));if(extras.length!==5&&extras.length!==6)throw Error("extras");
const good=W[15];
const bad=allBad;
const f=(i,cost)=>{nodes++;if(cost>best)return;if(i<0){if(bad.some(m=>{let u=good;for(let j=0;j<12;j++)if(m>>j&1)u^=V[j];return pop[u]<3;}))return;mask.fill(0);for(let j=0;j<12;j++)for(let k=0;k<7;k++)if(R[j]>>k&1)mask[k]|=1<<j;const max=Math.max(...mask.map(m=>{let w=0;for(;m;m&=m-1)w++;return w;}));if(cost+2>min)return;let hit=0;for(let j=0;j<7;j++){const R=[];for(let k=0;k<bad.length;k++){const x=rawBad[k];if(wt(x&mask[j])%2&&[...mask].filter(q=>wt(q&x)%2).length===3)R.push(x);}
const repairs=[];for(const q of qm){if(wt(q)+cost+1>min)break;if(!mask.includes(q)&&R.every(x=>wt(x&q)%2)){repairs.push(q);if(repairs.length===2)break;}}
if(repairs.length===2){hit++;const tot=cost+wt(repairs[0])+wt(repairs[1]);if(tot<=min){min=tot;sol={cost,mask:[...mask],j,repairs};}}}
if(hit)passed++;return;}let t=0;for(let j of unions[i])t^=V[j];let k=indices.indexOf(i);for(let v of k<0?extras:[A[k]]){R[i]=v^t;V[i]=v;f(i-1,cost+pop[R[i]]);}};f(11,0);}
if(min!==19||!sol)throw Error([min,sol]); console.log({min,sol,passed,nodes,reps:seen.size});
```

A policy with two lies and nine reads remains unsettled by this local result.
