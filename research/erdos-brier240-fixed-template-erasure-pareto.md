# The period-240 Brier repair has three one-erasure Pareto points

The [19-prime cardinality optimum](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md) does not optimize robustness. Keep its fixed old phases and allow any sub-bank of the fifteen old guards and any phases on the six available new primes. Require full Brier coverage before an erasure. For the two objectives below, allowing all 21 guards is without loss: adding guards to a full cover cannot create a newly exclusive phase and cannot destroy dual coverage. Distinct integer representatives larger than all divisors exist by CRT for every selected phase assignment.

The sharp frontier is:
```
maximum signed cells lost in one erasure | phases surviving every one erasure on both signs
                  104                    |                    28
                  105                    |                    31
                  107                    |                    32
```
In particular the best worst-case surviving signed count is 376 out of 480; there are 48 all-guard assignments attaining that minimum loss. In the first example, deleting 3 alone loses 104 signed cells. Maximizing the number of robust two-sign phases to 32 costs at least three more cells of worst-case loss. The fixed family cannot give a full one-erasure Brier cover. The distinction is analogous to the archive's [full-cover joint-erasure spectrum](https://github.com/eliottcassidy2000/math/blob/a247d733e2234239736417d98291c21e91e49b09/research/euler-riesel-full-cover-joint-erasure-spectrum.md): balancing signed ownership and balancing common robust phases are not the same.

The example phases (minus residues, in the new-guard order 257, 97, 673, 4278255361, 394783681, 46908728641) for the three points are
```
7 47  6 63 159 78
7 15 47  2 198 78
7 15 47 38  78  2
```
The plus residue for each new guard is one half-order later.

## Exact finite exhaustion

The old bank leaves twelve named signed cells. At each partial assignment choose an uncovered hole with fewest legal remaining guard placements, and choose one placement hitting it. Any completion must take one of those branches. Once all holes are covered, fill every unassigned guard arbitrarily and deduplicate completed ordered phase vectors. This gives **4,504** distinct full-cover assignments with all six new guards. Count exclusive cells for each physical guard (exact loss if erased), and separately count exponents with at least two hits on each sign. Taking nondominated results yields the table. This is the fixed-base family, not a statement about unrestricted Brier progressions.

```js
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]], B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]],N=240;
const mask=(d,r,s)=>Array.from({length:480},(_,i)=>i).filter(i=>i<N?r!==null&&i%d===r:s!==null&&(i-N)%d===s);
const old=A.map(([,d,r,s])=>mask(d,r,s)),bc=new Uint8Array(480);for(const a of old)for(const i of a)bc[i]++;
const holes=Array.from({length:480},(_,i)=>i).filter(i=>!bc[i]);const P=B.map(([,d])=>Array.from({length:d},(_,r)=>{const c=mask(d,r,(r+d/2)%d);return {r,c,h:holes.reduce((a,j,i)=>a|((c.includes(j)?1:0)<<i),0)}})), H=(1<<holes.length)-1;
const cover=holes.map((_,i)=>P.flatMap((a,j)=>a.filter(x=>x.h>>i&1).map(x=>[j,x])));
const u=new Int16Array(6).fill(-1),dedupe=new Set(),memo=new Set();let calls=0,terminal=0,minLoss=480,maxDouble=-1,pareto=new Map();
function record(){const key=u.join();if(dedupe.has(key))return;dedupe.add(key);let C=bc.slice(),masks=P.map((z,i)=>z[u[i]].c);for(const c of masks)for(const i of c)C[i]++;let losses=old.concat(masks).map(a=>a.reduce((s,i)=>s+(C[i]===1),0));let worst=Math.max(...losses),alone=losses.reduce((a,b)=>a+b,0),dual=0;for(let i=0;i<N;i++)if(C[i]>1&&C[N+i]>1)dual++;
 if(worst<minLoss)minLoss=worst;if(dual>maxDouble)maxDouble=dual;let k=[worst,alone,dual].join();if(!pareto.has(k))pareto.set(k,{count:0,u:[...u],losses});pareto.get(k).count++;}
function fill(i){if(i===6){record();return;}if(u[i]>=0){fill(i+1);return;}for(const z of P[i]){u[i]=z.r;fill(i+1);}u[i]=-1;}
function f(h){calls++;const key=u.join();if(memo.has(key))return;memo.add(key);if(h===H){terminal++;fill(0);return;}let best=null;for(let i=0;i<holes.length;i++)if(!(h>>i&1)){let x=cover[i].filter(([j])=>u[j]===-1);if(best===null||x.length<best.length)best=x;}
 for(const [j,z] of best){u[j]=z.r;f(h|z.h);u[j]=-1;}}
f(0);
const sorted=[...pareto].sort((a,b)=>{const x=a[0].split(',').map(Number),y=b[0].split(',').map(Number);return x[0]-y[0]||x[1]-y[1]||y[2]-x[2];});
const F=sorted.filter(([k])=>{const [w,,d]=k.split(',').map(Number);return !sorted.some(([other])=>{const [v,,e]=other.split(',').map(Number);return v<=w&&e>=d&&(v<w||e>d);});});
if(dedupe.size!==4504||minLoss!==104||maxDouble!==32||F.map(x=>x[0]).join("|")!=="104,272,28|105,275,31|107,276,32")throw Error(JSON.stringify(F));
console.log(F);
```
