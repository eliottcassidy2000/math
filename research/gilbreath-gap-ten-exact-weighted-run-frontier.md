# Ten-gap budgets at the cap-ten prime-run ceiling

The [75-prime ceiling and six extremizers](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md) only record the maximum gap. The stronger question is how often this maximum has to appear. The answer is an exact minimum-cost path problem after the prime-wheel restrictions. Use the gap itself as a marked color, as in the archive's [address versus survival distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md): retaining a site and avoiding an expensive transition are different constraints.

For an n-site admissible template with all full gaps at most 10, the minimum number of full gaps exactly 10 is

| n | minimum |
|---|---:|
| 54–58 | 4 |
| 59–62 | 5 |
| 63–64 | 7 |
| 65–66 | 8 |
| 67–69 | 9 |
| 70 | 10 |
| 71–74 | 12 |
| 75 | 13 |

These are **unconditional lower bounds on the number of 10-gaps in any actual consecutive-prime run of the indicated size**, and are exact for admissible templates. In particular 11 ten-gaps allow at most 70 primes, not 71; 12 allow at most 74. The sharpness for actual runs is conditional on Dickson, using the same [composite guard construction](https://github.com/eliottcassidy2000/math/blob/b3e038df1ee002b035afde626529bad6b685cce7/research/gilbreath-generic-rail-consecutive-prime-guard-linear-log-modulus.md) as for the ceiling.

## Why the weighted search is exhaustive

Begin with components of reduced residues modulo 19# cut at gaps greater than 10. A valid set of 54 or more sites lies wholly inside one component. For each normalized component V, if some prime p has all residues represented in V, any admissible subset of V must omit an entire p-residue class. Remove each class in turn, recut at the large gaps, and normalize the surviving components. Each such split strictly decreases the number of sites. If V already omits a class at p, every subset does also; there is no need to branch on that prime. When no prime is full, all subsequences are admissible. A larger prime than the number of sites cannot be full, so the search terminates without an untested tail. This obstruction-only rule is important: voluntarily deleting at nonconflicting primes is redundant when one later searches every allowed subsequence.

Inside a terminal component use directed edges i→j for 0<V[j]−V[i]≤10, of cost 1 at difference 10 and 0 otherwise. With D[j,1]=0, the exact minimum for an n-site path ending at j is the minimum over incoming edges of D[i,n−1] plus that edge cost. Taking the minimum over endpoints and components proves the table. Simply counting tens in entire wheel components would miss the optimization: a deleted site can turn two cheap gaps into one 10-gap. The search found 262 base components, 16,714 distinct visited normalized components and 14,318 terminal ones.

An actual run starting above 113 is directly admissible for all tested primes up to 113, and for larger primes by the bound of 75 on the number of sites (or the wheel computation itself). Any run starting at or below 113 cannot contain 54 sites: every successive gap up to 113 is at most 10, with 30 primes, and 113→127 blocks it.

Two consecutive lengths show the discontinuity. An attaining 70-site template spans 390 and has gap counts (14,12,25,8,10) in the order (2,4,6,8,10); one attaining 71 sites spans 438 with counts (9,13,20,16,12). The jump is a budget result, not a claim that every 70-site witness extends, or that a Gilbreath first difference stays large.

## Replay

~~~js
const P=9699690,G=10,N=54,A=new Uint8Array(P);
for(const p of [2,3,5,7,11,13,17,19])for(let j=0;j<P;j+=p)A[j]=1;
let V=[],v=[];
const flush=()=>{if(v.length>=N)V.push(v.map(x=>x-v[0]));v=[];};
for(let x=23;x<=P+1;x+=2)if(!A[x%P]){ if(v.length&&x-v.at(-1)>G)flush();v.push(x); }flush();
function add(V,p){const S=new Map();for(const u of V)for(let c=0;c<p;c++){
let w=[];const add=()=>{if(w.length>=N){const z=w.map(x=>x-w[0]);S.set(z.join(),z);}w=[];};
for(const x of u)if(x%p!==c){if(w.length&&x-w.at(-1)>G)add();w.push(x);}add();}
return [...S.values()];}
if(V.some(v=>v.length>113))throw Error('extend final prime list');
const input=V.length, queue=V, seen=new Set(), out=[];
const ps=[23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113];
while(queue.length){const v=queue.pop(), t=v.join();if(seen.has(t))continue;seen.add(t);
let p;for(const q of ps){if(q>v.length)break;if(new Set(v.map(x=>x%q)).size===q){p=q;break;}}
if(!p){out.push(v);continue;}
queue.push(...add([v],p));}
V=out; const stats={input,visited:seen.size,terminal:out.length};
const best=Array.from({length:76},()=>Infinity), witness=new Array(76);
for(const v of V){
const C=v.map(()=>Array(76).fill(Infinity)), W=v.map(()=>Array(76));
for(let j=0;j<v.length;j++){C[j][1]=0;W[j][1]=[v[j]];
for(let i=j-1;i>=0&&v[j]-v[i]<=10;i--)for(let k=2;k<=76;k++){
const x=C[i][k-1]+(v[j]-v[i]===10?1:0);
if(x<C[j][k]){C[j][k]=x;W[j][k]=[...W[i][k-1],v[j]];}}
for(let k=N;k<=75;k++)if(C[j][k]<best[k]){best[k]=C[j][k];witness[k]=W[j][k];}}
}
if(JSON.stringify(stats)!==JSON.stringify({input:262,visited:16714,terminal:14318}))throw Error('search census');
if(best.slice(N).join()!=='4,4,4,4,4,5,5,5,5,7,7,8,8,9,9,9,10,12,12,12,12,13')throw Error('minimum costs');
console.log(stats,best.slice(N));
~~~
