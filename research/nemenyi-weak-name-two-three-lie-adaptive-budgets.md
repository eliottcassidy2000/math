# Feedback saves up to two reads on the weak-name bank

Assume the named core of one [five-clique](nemenyi-ten-slab-six-name-gauge-code-distance.md#the-nearest-neighbor-graph-is-a-union-of-five-cliques) is given. Its [physical read alphabet](heraclitus-cubic-gauge-weak-name-singleton-pair-read-budget.md) has three copies per singleton, one per pair, and 101 constant sites; normalize known per-site orientation. Unknown calibration complements all reports. The sign of the gauge can be part of the hidden data. The sharp fixed budgets are in [the full fixed profile](shannon-cubic-weak-name-full-fixed-distance-profile.md).

| Fault budget | Fixed: name | Adaptive: name | Fixed: name + sign | Adaptive: name + sign |
|---|---:|---:|---:|---:|
| Two wrong | 9 | 9 | 11 | 10 |
| Two wrong, one announced erasure | 10 | 10 | 12 | 11 |
| Three wrong | 14 | 12 | 15 | 13 |

In particular the first two rows do not gain from feedback if the sign is known, whereas the third gains two reads in either model. The listed mixed row spends one additional attempt for the flagged erasure even though the site is gone.

## Exact recursion and verification

A state records the masks of candidates matching exactly 0,1,...,e past wrong reports, the remaining copies of each physical question, and the time and erasure budgets. For a binary reply intersect each mask with the matching side and add the mismatching names from the preceding error level. For an erased reply keep all masks unchanged, decrement the time and erasure budgets, and spend a physical copy. A question only succeeds if **every** allowed reply succeeds. The code also traverses each successful tree for each hidden state and every legal schedule, asserting it never consumes too many copies. Constant-site attempts are useless when calibrated and are allowed, up to the total read budget, in the signed run. The site inventory contains more than enough different constants.

For a necessary bound, the adversary may spend all s remaining erasures first. In k−s remaining binary rounds the weight of a state is Σ_j |A_j| Σ_{t=0}^{e−j} C(k−s,t); distinct labels cannot share a transcript. Prune only when that weight exceeds 2^(k−s), or an allowed reply fails the same test at its next depth. Early leaves can be padded by unused physical sites for this bound. Since more attempts cannot harm, excluding one below each claimed adaptive optimum excludes all shorter counts. The result is exact search with replayed trees, not an assertion that the transcript bound alone is sharp.

~~~js
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
const Q=[1,2,4,8,16];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)Q.push((1<<i)|(1<<j));Q.push(0);
function play(signed,e,s,q){
 const all=signed?1023:31, masks=Q.map(m=>signed?m|((31^m)<<5):m),root=[all,...Array(e).fill(0)],memo=new Map();
 const choose=(n,k)=>k===0?1:k>n?0:choose(n-1,k-1)+choose(n-1,k);
 const W=Array.from({length:q+1},(_,k)=>Array.from({length:e+1},(_,j)=>Array.from({length:e-j+1},(_,t)=>choose(k,t)).reduce((x,y)=>x+y,0)));
 const rem=Q.map((_,i)=>i<5?3:i<15?1:q),union=v=>v.reduce((a,b)=>a|b,0);
 const wt=(v,k)=>v.reduce((z,x,i)=>z+pc(x)*W[k][i],0);
 function go(v,k,s){
  let x=union(v);if(pc(x)<=1)return x;
  if(k<=s||wt(v,k-s)>2**(k-s))return null;
  const key=[...v,k,s,...rem].join(",");if(memo.has(key))return memo.get(key);
  const cand=[];
  for(let j=0;j<(signed?16:15);j++)if(rem[j]>0){
   const m=masks[j], z=all^m;
   const D=v.map((z0,i)=>(z0&z)|(i?v[i-1]&m:0)), E=v.map((z0,i)=>(z0&m)|(i?v[i-1]&z:0));
   const w=Math.max(wt(D,k-s-1),wt(E,k-s-1));
   if(w<=2**(k-s-1))cand.push([w,j,D,E]);
  }
  cand.sort((a,b)=>a[0]-b[0]);let found=null;
  for(const [w,j,D,E] of cand){
   rem[j]--;
   const a=go(D,k-1,s);
   if(a!==null){
    const b=go(E,k-1,s);
    if(b!==null){const c=s?go(v,k-1,s-1):0;if(c!==null)found=[j,a,b,c];}
   }
   rem[j]++;
   if(found)break;
  }
  memo.set(key,found);return found;
 }
 const tree=go(root,q,s);if(tree===null)return [false,memo.size];
 function check(t,j,l,h,used,k){
  if(!Array.isArray(t)){if(t!==1<<j||k>q)throw Error("incorrect");return}
  const i=t[0];if(++used[i]>rem[i])throw Error("copy");
  const b=(masks[i]>>j)&1;
  check(t[1+b],j,l,h,used,k+1);
  if(l)check(t[2-b],j,l-1,h,used,k+1);
  if(h)check(t[3],j,l,h-1,used,k+1);
  used[i]--;
 }
 for(let j=0;j<(signed?10:5);j++)check(tree,j,e,s,Array(16).fill(0),0);
 return [true,memo.size];
}
for(const [sg,e,s,q] of [[false,2,0,9],[true,2,0,10],[false,2,1,10],[true,2,1,11],[false,3,0,12],[true,3,0,13]]){
 if(play(sg,e,s,q-1)[0]||!play(sg,e,s,q)[0])throw Error("incorrect optimum");
}
~~~

The physical question distinction is the same as in the [two-family Petersen edge bank](nemenyi-petersen-both-gauge-families-physical-edge-threshold.md), while the optimum here is for five placements within one known core, not for all six-name gauges or for actual prime gaps.
