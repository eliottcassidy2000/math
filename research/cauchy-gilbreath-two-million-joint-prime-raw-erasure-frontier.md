# Two million gaps: exact mixed prime-test and raw-read frontier

Keep the ten inherited prime tests from [Shannon's complete final-prefix certificate](https://github.com/eliottcassidy2000/math/blob/41ee84c61b1c735b1a6f524f37be207eae037630), the actual bands and parities, and the start 3. Target: the exact binary row 161 on 2,097,152 gaps, not recovery of the entire tape. A new test is priced as one extra prime modulus (a whole scan), or one exact raw gap read. The two prices are shown separately; they need not have equal practical costs. An extra prime is capped at 1409 unless stated otherwise. For one erasure, it is announced and can hit either kind of additional test; the original ten tests are always intact.

| Budget | Pareto frontier (extra prime tests, exact gap reads) |
|---|---|
| No erasures | (0,4), (1,2), (2,1), (3,0) |
| One announced erasure, fixed | (0,9), (1,6), (2,5), (3,4), (4,3) |

The fixed-1409 Pareto frontier also appears in [Shannon's independent calculation](https://github.com/eliottcassidy2000/math/blob/ad3ee6ed869bd2338f0fce4a5daa6acf45d27c92/research/shannon-gilbreath-two-million-joint-mixed-erasure-frontier.md) and [Neményi's independent calculation](https://github.com/eliottcassidy2000/math/blob/fd38b83f55fca6126142ea6edaa78c42750908a8/research/nemenyi-gilbreath-two-million-mixed-prime-gap-frontier.md). The new conclusions below are the sharp adaptive budget and the cutoff at 11 for attaining the optimum total.

**Adaptivity.** Five attempts are necessary and sufficient against one erasure, even when the only useful added prime allowed is 11. First try 11. If this test is erased, use any ordinary four-read cover of the six-pair graph. If it succeeds, the only remaining constraints are the two detached pairs at 1094423/1094424 and 1319944/1319945; read one member per pair and use the partner if a read is erased. With no useful extra prime the sharp adaptive budget is six by [Euler's physical-read result](https://github.com/eliottcassidy2000/math/blob/d4812e1c4223b01fab6b02c60827675d909d09d9/research/euler-gilbreath-two-million-adaptive-physical-erasure.md). For the lower bound of five at cap 1409, four attempts with one loss could leave at most three successes. The only ordinary three-instrument banks are the pure {11,61,151} or the mixed ones using 11 and two raw reads, or 11 plus one of {61,151} and one raw read. Every one requires 11. On an erasure-free path the policy either queries 11, or needs four successful instruments without 11. If the strategy needs four attempts on its erasure-free path, erase the fourth; the first three were not sufficient. If it finishes in three, erase its test at 11 instead. The remaining at most three successes, none at 11, cannot suffice. This proves the lower bound without a decision-tree search.

## One joint clause bank, not two separate projections

A bad decision-diagram leaf prescribes path choices. Unspecified blocks may all be filled with the true tape, which satisfies any new prime test and any observed exact gap value. For the prescribed blocks, keep *both* the raw gap positions differing from the true tape and the prime factors of any proposed composite position. Exactly those instruments reject the cylinder. No instrument outside the joint support can certify away that particular bad leaf. Thus requiring one hit, or two hits to survive one announced erasure, is necessary and sufficient.

Using the 17 hot cells from the [physical support replay](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md) gives 555 bad leaves and 97 *joint* supports before reduction. Deleting inclusion supersets after restricting to the cap yields exactly the six rows in the replay below. Positive integers are zero-based gap positions; negative integers mean prime tests of their absolute value. In particular, putting -11 onto four clauses is what pays for two fewer exact reads in the ordinary mixed optimum. Reducing the two marginal banks before pairing them would lose this information.

At cap 151 the same frontiers hold; at cap 61 the no-erasure frontier ends at (2,1) and the one-erasure frontier at (3,4). At cap 11 they are (0,4),(1,2) and (0,9),(1,6), respectively. Thus the minimum total in the fixed one-erasure model is seven, already attained with just 11 as an added prime. For instance, take modulus 11 and read both members of the two detached surviving pairs, together with 1319942 and 1319932. Every clause is hit at least twice.

## Replay

```js
const C=[[1094423,1094424,-151],[1319944,1319945,-61],[1319942,1319943,-11],[1319942,1319945,-11,-23,-61],[1319932,1319935,-11,-17,-53,-521],[1319942,1319946,-11,-23,-31,-53,-61,-409]];
function frontier(C,e){
 const U=[...new Set(C.flat())], M=C.map(c=>c.reduce((a,v)=>a|(1<<U.indexOf(v)),0));
 const neg=U.reduce((a,v,i)=>v<0?a|(1<<i):a,0), res=new Map();
 function pop(m){let q=0;for(;m;m&=m-1)q++;return q;}
 for(let s=0;s<1<<U.length;s++){
  if(!M.every(m=>{const q=m&s;return q&&(!e||(q&(q-1)));}))continue;
  const p=pop(s&neg),r=pop(s&~neg);res.set(p,Math.min(res.get(p)??Infinity,r));
 }
 let b=Infinity;return [...res].sort((x,y)=>x[0]-y[0]).filter(([p,r])=>r<b&&(b=r,true));
}
if(JSON.stringify(frontier(C,0))!=="[[0,4],[1,2],[2,1],[3,0]]")throw Error("ordinary");
if(JSON.stringify(frontier(C,1))!=="[[0,9],[1,6],[2,5],[3,4],[4,3]]")throw Error("erasure");
if(JSON.stringify(frontier(C.map(c=>c.filter(x=>x>=-11)),1))!=="[[0,9],[1,6]]")throw Error("low cap");

```

To regenerate the six compact clauses, take the original JS fixture and decision diagram from the [million-gap stream proof](https://github.com/eliottcassidy2000/math/blob/2ddf7769d826727723f33d35572092b5dfd0c89b/research/shannon-gilbreath-million-prefix-sharp-146-one-prime-augmentation.md). Use the 17-cone loop and diff function in the physical support replay, and carry a second list of factor rejects through the same recursive calls. Full replacement for the part from the stream's `let sets=new Map()` to the closing brace:
```js
let supports=new Map(),cells=[1094274,1094275,1319782,1319783,1319790,1319791,1319814,1319815,1319818,1319822,1319823,1319846,1319847,1319850,1319851,1319854,1319855],witnesses=0;
function diff(v,k){const b=blocks[v],x=b.opts[k];let z=[];for(let i=0;i<x.length;i++)if(x[i]!==raw[b.a+i])z.push(b.a+i);return z}
let factCache=new Map(),joint=new Map();
 function factors(v,k){let key=v+','+k,z=factCache.get(key);if(z)return z;let b=blocks[v],p=b.pos,F=new Set;for(let x of b.opts[k]){p+=2*x;let n=p,fs=[];for(let q of P){if(q*q>n)break;if(n%q===0){fs.push(q);while(n%q===0)n/=q}}if(n>1)fs.push(n);if(fs.length>1||fs[0]!==p){for(let q of fs)F.add(q)}}z=[...F];factCache.set(key,z);return z}
function bad(x,j,F=[],G=[]){if(x<256){if(x>1){witnesses++;let z=[...new Set(F)].sort((a,b)=>a-b);if(!z.length)throw Error('empty');let key=z.join(',');const fac=[...new Set(G)].sort((a,b)=>a-b);joint.set(key+'|'+fac.join(','),[z,fac]);if(!supports.has(key))supports.set(key,[j,x,z])}return}let [v,c]=nodes[x];for(let k=0;k<c.length;k++)bad(c[k],j,F.concat(diff(v,k)),G.concat(factors(v,k)))}
let counts=[];for(let j of cells){let a=Uint32Array.from({length:d+1},(_,i)=>source(j+i)),b=a.slice(),n=a.length;while(n>1){for(let i=0;i<n-1;i++)b[i]=apply(a[i],a[i+1]);[a,b]=[b,a];n--}let old=witnesses;bad(a[0],j);counts.push([j,witnesses-old]);gc();}
let S=[...supports.values()].sort((a,b)=>a[2].length-b[2].length),minimal=[];for(let x of S)if(!minimal.some(y=>y[2].every(t=>x[2].includes(t))))minimal.push(x);
return {joint:[...joint.values()],witnesses,counts,distinct:S.length,minimal,terminal:[...L[N]].map(x=>pos[N]+4*x)};

}
```
Invoke the function with ([3,5,13,43,47,67,193,761,1223,1409],2097152,1048576,161); form each signed clause from each joint pair as described above. The inferred terminal prime is 34,136,077. Keeping the original ten tests, every earlier leading entry is already safe.

Archive ledger: [Chan–Pak short-cycle ledger](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) motivates keeping the linked summaries in the same fiber, rather than intersecting marginal covers; [marked Zeckendorf pairings](https://github.com/eliottcassidy2000/math/blob/54039b08648f29cd42ec19f12b914baaaed0b003/research/eight-plane-determinant-ferrers-guarded-carry-intersections.md) motivate tagging every coordinate by read type; [median overlap](https://github.com/eliottcassidy2000/math/blob/99db42f87bc225b9dd16cffd78c96ec1775d4486/research/mixed_prime_star_median_first_overlap_parity_20261214.md) motivates recording the shared 11 mark rather than counting available tests on each side in isolation. No outside theorem or physical equivalence is asserted.

This is final-prefix certification in a wheel relaxation. It does not certify arbitrary intermediate stopped prefixes, prime adjacency, or infinite renewal.
