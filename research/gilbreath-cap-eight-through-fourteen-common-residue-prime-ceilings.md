# Exact common-residue ceilings under small full-gap caps

Combine the [cap-ten weighted wheel search](https://github.com/eliottcassidy2000/math/blob/6b0561e30b59b95c01329f3c2ca8c39125fa9a56/research/gilbreath-gap-ten-exact-weighted-run-frontier.md) with the [marked common-residue distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-rail-lists-and-common-residue-guards.md). Let G cap **ordinary** gaps, start at an odd prime, and require one residue c mod 3 for every absolute difference between consecutive **half-gaps**. A row with L first differences occupies L+2 prime vertices. The following are unconditional ceilings on the number of actual consecutive prime vertices and exact maxima of fully admissible templates:

| Full-gap cap G | c=0 | c=1 | c=2 | Observed through 20 million, c=0/1/2 |
|---:|---:|---:|---:|:---|
| 8 | 4 | 13 | 6 | 4 / 10 / 6 |
| 10 | 4 | 32 | 7 | 4 / 12 / 7 |
| 12 | 14 | 33 | 7 | 9 / 13 / 7 |
| 14 | 14 | 60 | 22 | 9 / 15 / 10 |

The cap-10 unfiltered ceiling 75 thus drops to 32 on the union of the three common-residue branches. For cap 14 the unfiltered ceiling 253 drops to 60. Under cap 10 both the residue-zero and residue-two ceilings are already attained by actual runs starting at 251 and 121327, respectively. In the residue-one cap-14 branch, the base wheel 19# alone permits 69 vertices; the later branches really matter.

## Exact search

Start with all components of reduced residues modulo 19#, cut at each ordinary gap greater than G, then normalize. For any component C, first solve the longest-path problem with state (current offset, previous half-gap). A new edge of half-gap d may follow h only if |d−h|≡c mod 3. Intermediate offsets may be skipped, and the edge uses their **actual** separation. This gives an upper bound for every subset of the component, not just for paths using all its sites.

If a prime p is full on C, any admissible path must omit one p-class. Branch over all removed p-classes and cut again at the big gaps; normalize and deduplicate. Components whose path bound is no better than a known admissible witness can be discarded. At a terminal component no prime up to its cardinality is full, so every path it contains is fully admissible. Larger primes cannot be full. The witnesses thus attain the wheel ceilings, but in general are not proved actual prime runs. Unlike an unrestricted length extremizer, inserting another prime into such a template could change the common residue, so the automatic composite-guard argument does **not** follow from this extremality. Conditional consecutive realization can instead use [separate Dickson guards](https://github.com/eliottcassidy2000/math/blob/b3e038df1ee002b035afde626529bad6b685cce7/research/gilbreath-generic-rail-consecutive-prime-guard-linear-log-modulus.md).

Any actual prime run starting above the largest prime on which the search branches must obey all those wheel exclusions. The largest branch prime here is 43. Starts at or below 43 were checked directly; for the four caps their respective maxima are all 3/8/4 and do not beat the claimed ceilings. To check a purported violation starting that low it suffices to examine its first ceiling-plus-one vertices, which lie below 1,001.

Replay (the witnesses in output are normalized):
```javascript
const P=9699690,A=new Uint8Array(P);
for(const p of [2,3,5,7,11,13,17,19])for(let i=0;i<P;i+=p)A[i]=1;
const isP=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const ps=Array.from({length:500},(_,i)=>i).filter(p=>p>=23&&isP(p));
const results=[];
for(const G of [8,10,12,14]){
const W=G/2+1;
function dp(v,c,want=false){
 let D=new Uint16Array(v.length*W),prev=want?new Int32Array(v.length*W).fill(-1):null,best=1,end=0;
 for(let j=0;j<v.length;j++)for(let i=j-1;i>=0&&v[j]-v[i]<=G;i--){
  const d=(v[j]-v[i])/2,s=j*W+d;let z=2,zp=-1;
  for(let h=1;h<W;h++)if(Math.abs(d-h)%3===c){
   const q=D[i*W+h]+1;if(q>z){z=q;zp=i*W+h;}
  }
  if(z>D[s]){D[s]=z;if(want)prev[s]=zp;}
  if(z>best){best=z;end=s;}
 }
 if(!want)return best;
 let path=[v[Math.floor(end/W)]];
 while(end>=0){const j=Math.floor(end/W),d=end%W;
  if(d&&prev[end]===-1)path.push(v[j]-2*d);
  end=prev[end];if(end>=0)path.push(v[Math.floor(end/W)]);
 }
 return [best,path.reverse()];
}
const C=new Map();let v=[];
function save(){if(v.length>=2){const z=v.map(x=>x-v[0]);C.set(z.join(),z);}v=[];}
for(let x=23;x<=P+1;x+=2)if(!A[x%P]){if(v.length&&x-v.at(-1)>G)save();v.push(x);}save();
for(let c=0;c<3;c++){
 const Q=[...C.values()].map(v=>[dp(v,c),v]).sort((a,b)=>a[0]-b[0]);
 let best=0,witness=[],seen=new Set(),top=19;
 while(Q.length){
  const [k,v]=Q.pop();if(k<=best)continue;
  const key=v.join();if(seen.has(key))continue;seen.add(key);
  if(v.length>=500)throw Error("extend prime list");
  const p=ps.find(p=>p<=v.length&&new Set(v.map(x=>x%p)).size===p);
  if(!p){[best,witness]=dp(v,c,true);continue;}
  top=Math.max(top,p);
  for(let r=0;r<p;r++){
   let a=[];
   function take(){if(a.length>best){const z=a.map(x=>x-a[0]),h=dp(z,c);if(h>best)Q.push([h,z]);}a=[];}
   for(const x of v)if(x%p!==r){if(a.length&&x-a.at(-1)>G)take();a.push(x);}
   take();
  }
 }
 results.push(best);if(top>43)throw Error("extend small-start check");
 console.log(G,c,best,witness.map(x=>x-witness[0]));
}}
if(results.join()!=="4,13,6,4,32,7,14,33,7,14,60,22")throw Error(results);
const N=20_000_000,B=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!B[p])for(let j=p*p;j<=N;j+=p)B[j]=1;
const p=[];for(let j=3;j<=N;j+=2)if(!B[j])p.push(j);
const g=p.slice(1).map((x,i)=>(x-p[i])/2);
for(const G of [8,10,12,14]){
 const actual=[0,0,0],small=[0,0,0];
 for(let i=0;i+2<p.length;i++){
  if(2*g[i]>G||2*g[i+1]>G)continue;
  let j=i+1;const c=Math.abs(g[j]-g[j-1])%3;
  while(j<g.length&&2*g[j]<=G&&Math.abs(g[j]-g[j-1])%3===c)j++;
  const n=j-i+1;actual[c]=Math.max(actual[c],n);
  if(p[i]<=43)small[c]=Math.max(small[c],n);
 }
 console.log(G,actual,small);
}
```

The [periodic stride atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-run-periodic-charge-versus-congruent-clusters.md) separates these capped common-residue patterns from fixed-period runs. The [named-address survival atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) motivates keeping the last gap when composing path segments, rather than only the length. [Large-modulus actual-prime charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/actual-prime-large-modulus-run-no-height-cap.md) is a different way to dispense with a small cap; this exact sieve does not replace that quantitative step. In particular none of these finite-cap ceilings are uniform when the gap cap grows, and the leading wall is not checked.
