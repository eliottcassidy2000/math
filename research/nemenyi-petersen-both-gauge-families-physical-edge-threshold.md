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
