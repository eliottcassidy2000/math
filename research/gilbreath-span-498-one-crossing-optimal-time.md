# Span 498: the cost of allowing triple rewrites only at offset 302

Start at the published ceiling-149 seed, with a hole at physical offset 80. Euler's [full census](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/research/gilbreath-span-498-full-triple-closure.md) separates the 1,592 assignments into a 1,160-vertex old pair component and a 432-vertex new pair component. All 154 crossing edges have their new endpoint at offset 302. Here a legal round changes at most two residues, except for crossing edges where three changes are allowed. A crossing edge is treated as reversible; all claimed optimal routes from the seed need just one forward crossing.

**The one-bridge rule preserves reachability but not time.** In the new component the exact shortest-time histogram is:

| Rounds | Assignments |
| --- | ---: |
| 2 | 2 |
| 3 | 48 |
| 4 | 234 |
| 5 | 148 |

Allowing arbitrarily many crossings does not improve any of these times. Allowing triple rewrites *inside* either pair component is different: 55 assignments tie their unrestricted time, 332 lose one round, and 45 lose two rounds. One of the latter has changed residues (prime:residue) 47:32, 89:65, 97:78, 101:43, 107:40, 113:10, 127:106, 137:58 (all other residues unchanged), taking five rounds under the rule and three unrestricted.

If just **one fixed** bridge target must be chosen in advance while the final assignment can be anywhere in the new component, the optimal worst time rises to **six**. Exactly seven of the 90 bridge targets attain six when entered by their closest old neighbor. This is a distinction between choosing the bridge in response to the destination and having a single gateway.

## Certificate

For fixed bridge target t the least single-crossing time to new vertex v is
`min_(s~t) d_old(seed,s) + 1 + d_new(t,v)`.
Taking the minimum over t is exact for routes with precisely one triple crossing. Take a BFS on the graph of pairs plus all crossings to check whether several crossings could help, and a BFS on all triples for the unrestricted comparison. For a bridge chosen before seeing v, take the maximum over v first instead: replace the last distance with the pair eccentricity of t. These comparisons use actual assignments rather than the projected hole labels.

Append the following to Euler's linked complete replay immediately after `const Nq=q.length, ind=new Map(q.map((s,i)=>[s,i]));`, replacing everything below that line. All distances count parallel rounds. This is a finite residue-cover model, not evidence for occurrence on consecutive primes.

```js

const adj=(allow)=>rows.map((row,i)=>row.slice(1).flatMap((m,k)=>[...m.keys()].filter(t=>allow(k+1,i,ind.get(t))).map(t=>ind.get(t))));
const a=adj((d,i,j)=>d<=2), all=adj(()=>true), cut=adj((d,i,j)=>d<=2||(i<1160)!=(j<1160));
function bfs(g, i) { const ds=new Int16Array(q.length).fill(-1), que=[i]; ds[i]=0; for(let j=0;j<que.length;j++)for(const v of g[que[j]])if(ds[v]<0){ds[v]=ds[que[j]]+1;que.push(v)} return ds;}
const dd=bfs(a,0), unrestricted=bfs(all,0), onlyCross=bfs(cut,0), best=new Int16Array(q.length).fill(999);
const gates=[];const targets=new Map();
for(let i=0;i<1160;i++)for(const [t,h] of rows[i][3])if(ind.get(t)>=1160){const j=ind.get(t);if(h!==151)throw Error("non-302");targets.set(j,Math.min(targets.get(j)??999,dd[i]));gates.push([i,j]);}
const decode=s=>Array.from(s,(c,i)=>[P[i],c.charCodeAt(0)]).filter(([p,r],i)=>r!==R[i][1]);
const eccentric=[];
for(const [j,len] of targets){const ds=bfs(a,j),ecc=Math.max(...ds);eccentric.push([len+1+ecc,j,len,ecc]);for(let k=1160;k<q.length;k++)best[k]=Math.min(best[k],len+1+ds[k]);}
eccentric.sort((x,y)=>x[0]-y[0]);
const H={},loss={},comp={};let witness;
for(let i=1160;i<q.length;i++){const v=best[i], t=v-unrestricted[i], key=[v,onlyCross[i],unrestricted[i]].join();H[v]=(H[v]??0)+1;loss[t]=(loss[t]??0)+1;comp[key]=(comp[key]??0)+1;if(!witness||t>witness.t)witness={t,row:decode(q[i]),key};}
const opt=eccentric.filter(x=>x[0]===eccentric[0][0]);const opr=opt.map(z=>({z,zrow:decode(q[z[1]]),source:gates.filter(([i,j])=>j===z[1]&&dd[i]===z[2]).map(([i])=>decode(q[i]))}));
const closest = gates.filter(([i])=>dd[i]===1);
const result={n:q.length,gates:gates.length,H,loss,comp,witness,opt:opr.slice(0,3),numOpt:opt.length,numClosest:closest.length,maxPair:Math.max(...dd)};
if (JSON.stringify(H)!==\'{"2":2,"3":48,"4":234,"5":148}\' || JSON.stringify(loss)!==\'{"0":55,"1":332,"2":45}\' || opt.length!==7 || opt[0][0]!==6 || Object.keys(comp).some(k=>{const [u,v]=k.split(",");return u!==v})) throw Error("distance replay mismatch");
console.log(result);

```
