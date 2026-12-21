# Both Petersen gauge families: a nine-edge star can disappear, but then the next error costs five reads

This combines the [two orthogonal simplex gauge frames](shannon-petersen-regular-gauge-twelve-simplex-frames-rook-read-budget.md) with the [physical edge queries for the hidden coordinate](littlewood-petersen-slab-hidden-coordinate-one-lie.md). Here the opposition labels are known, but **either** regular switching family can be the true one, and an independent global calibration sign is unknown. This is a 24-state reconstruction problem on the 45 distinct physical edges of the ten labeled points. It is not the six-coordinate-plus-calibration problem, nor the unlabeled reconstruction problem.

Let d be the minimum distance of the retained edge words. Recovering the gauge and calibration with e wrong and s announced erased reads is possible exactly when 2e+s<d.

| Required d | Minimum fixed edge reads | Number of optimal banks |
|---:|---:|---:|
| 16 | 36 | 10 |
| 17 | 41 | 41,670 |
| 18 | 42 | 690 |
| 19 | 44 | 45 |
| 20 | 45 | 1 |
| 21 | Impossible | 0 |

In particular, with seven wrong reads and one announced erasure, omit all nine edges at one vertex: **the ten whole-star omissions are the only optimal choices**. With eight wrong reads no set of five edges can be omitted, so the cost jumps by five. The full bank corrects nine wrong reads but not ten (in contrast to a known gauge family).

## Proof

Use Petersen's symmetric signed matrix S=J−I−2A on the ten 2-subsets of five symbols. The regular gauges are the projective sign eigenvectors for eigenvalues +3 and −3. For a representative sign vector v, its edge word is (v_i v_j) on all unordered pairs, up to the common known factor S_ij, and calibration negates this entire word. If two representatives disagree at k vertices, their equal-calibration words disagree on the complete bipartite cut of size k(10−k); opposite calibration uses its complement. Within a simplex k=4 or 6, giving 24 or 21; across the eigenspaces orthogonality forces k=5, giving 25 or 20. Opposite calibration of the same projective gauge has distance 45. Exact unordered-pair multiplicities at distances 20,21,24,25,45 are 72,60,60,72,12.

This also explains the nine-edge saving without enumeration. The 36 cross-family minimum supports are unions of two 5-cliques, one on each shore. The symmetry on the ten partitions into complementary triples is transitive on physical edges: orient the two triples to intersect in two points and permute their four labeled intersection regions. This symmetry preserves the family of minimum supports, so each edge is in 36·20/45=16 of them. To preserve distance 16 every such support can lose at most 4 edges. Averaging gives 16t≤36·4, hence at most nine edges may be omitted. Omitting a star deletes four from each 20-support, at most five from each 21-support (two cliques of sizes 4 and 6), and at most nine from all higher supports; in the 24- and 25-supports only four, five or six are deleted because these are cuts. Therefore the residual distance is at least 16.

The remaining optimality and uniqueness counts are certified by an exhaustive finite recursion with the monotonicity certificate explicit: assigning an omitted edge consumes exactly one unit from each pairwise difference support containing it, and an omission would violate the target if and only if it consumes a unit from a spent support. Enumerate only increasing edge indices. Every feasible omission is reached once because its prefixes are feasible. Gauge enumeration in the same replay checks the input independently of the archived list.

The jump 36→41 is in the fixed **edge** budget. It is not the earlier 5→8 result for relative vertex bits, and none of these finite distances proves a statement about the Gilbreath prime tape.

~~~js
const E=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)E.push([i,j]);
const P=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)P.push((1<<i)|(1<<j));
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
const V=[];for(let v=0;v<1024;v+=2){
 const a=P.map((_,i)=>1-2*(v>>i&1));
 const z=P.map((x,i)=>P.reduce((s,y,j)=>s+(i===j?0:x&y?1:-1)*a[j],0));
 if([3,-3].some(e=>z.every((t,i)=>t===e*a[i])))V.push(v);
}
if(V.join()!=="0,220,234,316,358,402,570,598,676,840,910,1008")throw Error('gauges');
const masks=V.flatMap(v=>[0,1].map(s=>E.reduce((r,[i,j],k)=>r|(BigInt((v>>i^v>>j^s)&1)<<BigInt(k)),0n)));
const hist=Array(46).fill(0), dif=new Map();
for(let i=0;i<24;i++)for(let j=i+1;j<24;j++){
 const m=masks[i]^masks[j];
 const es=E.map((_,k)=>k).filter(k=>m>>BigInt(k)&1n);
 hist[es.length]++;dif.set(m,es);
}
if(hist.filter(Boolean).join()!=="72,60,60,72,12")throw Error('spectrum');
const U=[...dif.values()];
function gallery(D){
 const incidence=Array.from({length:45},(_,i)=>U.map((e,j)=>e.includes(i)?j:-1).filter(j=>j>=0));
 const score=U.map(e=>e.length-D), hist=Array(46).fill(0), best=[];
 let mx=0;
 function rec(i,k,mask){
  hist[k]++;
  if(k>=mx){if(k>mx){mx=k;best.length=0}best.push(mask);}
  for(;i<45;i++){
   const p=incidence[i];if(p.some(j=>score[j]===0))continue;
   for(const j of p)score[j]--;
   rec(i+1,k+1,mask|(1n<<BigInt(i)));
   for(const j of p)score[j]++;
  }
 }
 rec(0,0,0n);return [D,mx,hist[mx],best];
}
const star=Array.from({length:10},(_,i)=>E.reduce((s,e,j)=>e.includes(i)?s|(1n<<BigInt(j)):s,0n));
for(const [D,k,num] of [[20,0,1],[19,1,45],[18,3,690],[17,4,41670],[16,9,10]]){
 const a=gallery(D);
 if(a[1]!==k||a[2]!==num||D===16&&!a[3].every(m=>star.includes(m)))throw Error('puncture '+D);
}
~~~

## Sparse end: the exact cost of announced erasures

For the same 24-state physical-edge model, the fixed/feedback budgets are **6/5** with no faults, **8/6** with one announced erasure, and **9/7** with two erasures. One wrong answer needs nine fixed edges. The earlier high-distance table and these low-distance inputs refer to the same code.

The fixed witnesses are edge indices (zero-based in lexicographic order) {0,1,2,3,4,6}, the first eight star edges, and the entire nine-edge star respectively. To exclude smaller banks, it suffices to test sizes 5,7,8 at required distances 1,2,3, since enlarging a bank cannot decrease distance. Edge transitivity lets us include edge 0. The recursion prunes only if a difference support cannot be hit often enough by the remaining indices or the sum of residual requirements exceeds the remaining capacity. Each new coordinate separates only 12×12 unordered state pairs, so it can decrease that summed requirement over *distinct* support types by at most 144.

For feedback, erasing the first s replies gives the lower bound 5+s, because 24 states require five binary replies even with arbitrary questions. The recursion searches exact no-reread trees and explicitly replays all 888 state/schedule pairs for (q,s)=(5,0),(6,1),(7,2). Unlike a wrong reply, an announced erasure leaves the whole state set unchanged but spends the queried physical edge.

Append the following after the variables in the replay above.

~~~js

function fastFind(D,q){
const rows=U.map(e=>E.map((_,i)=>+e.includes(i)));
const left=rows.map(r=>r.reduceRight((a,v)=>[a[0]+v,...a],[0]));
const dr=new Uint8Array(rows.length);const inv=E.map((_,i)=>rows.map((r,j)=>r[i]?j:-1).filter(j=>j>=0));
const chosen=[0];for(const j of inv[0])dr[j]++;
let vis=0;const bad=k=>dr.reduce((n,d)=>n+Math.max(0,D-d),0);
function go(i,k){
 vis++;if(!k)return dr.every(n=>n>=D);
 if(45-i<k)return false;
 for(let j=0;j<dr.length;j++)if(dr[j]+Math.min(k,left[j][i])<D)return false;
 if(bad(k)>k*144)return false;
 for(;i<=45-k;i++){
  for(const j of inv[i])dr[j]++;chosen.push(i);
  if(go(i+1,k-1))return true;
  chosen.pop();for(const j of inv[i])dr[j]--;
 }return false;
}
return [D,q,go(1,q-1),chosen.slice(),vis];
}

const Q=E.map((_,k)=>masks.reduce((m,x,i)=>m|(Number(x>>BigInt(k)&1n)<<i),0));
function adaptive(d,s){
 const memo=new Map();
 function f(m,k,s,b){
  if(pc(m)<=1)return m;
  if(pc(m)>2**(k-s))return null;
  const key=[m,k,s,b].join(",");
  if(memo.has(key))return memo.get(key);
  for(let j=0;j<45;j++){
   if(b>>BigInt(j)&1n)continue;
   const a=m&Q[j],z=m^a,b1=b|(1n<<BigInt(j));
   if(!a||!z||Math.max(pc(a),pc(z))>2**(k-s-1))continue;
   const u=f(z,k-1,s,b1);if(u===null)continue;
   const v=f(a,k-1,s,b1);if(v===null)continue;
   const w=s?f(m,k-1,s-1,b1):null;if(s&&w===null)continue;
   const res=[j,u,v,w];memo.set(key,res);return res;
  }
  memo.set(key,null);return null;
 }
 const R=f((1<<24)-1,d,s,0n);
 if(R===null)return null;
 const schedules=[[]];if(s)for(let t=0;t<d;t++){schedules.push([t]);if(s===2)for(let u=t+1;u<d;u++)schedules.push([t,u]);}
 for(let i=0;i<24;i++)for(const t of schedules){
  let a=R,k=0;const used=new Set();
  while(Array.isArray(a)){
   const j=a[0];if(used.has(j))throw Error('repeat');used.add(j);
   a=a[t.includes(k++)?3:1+(Q[j]>>i&1)];
  }if(a!==1<<i||k>d)throw Error('bad');
 }return R;
}
for(const [D,m,works] of [[1,5,false],[1,6,true],[2,7,false],[2,8,true],[3,8,false],[3,9,true]])
 if(fastFind(D,m)[2]!==works)throw Error("fixed budget");
for(const [q,s] of [[5,0],[6,1],[7,2]])
 if(adaptive(q,s)===null)throw Error("feedback budget");
~~~
