# Exact class-only threshold budgets on the narrow consecutive Collatz rails

[Hadamard's full-location result](https://github.com/eliottcassidy2000/math/blob/7c0d1c13a9afd23c36bc0b6f0892d91e056dd739/research/collatz-consecutive-rails-1024-exact-sixteen-full-location.md) gives sixteen reads on the literal three-copy crop with 2,048 ordered boards. The [fixed checkpoints](https://github.com/eliottcassidy2000/math/blob/e4ed8b74923b463fdd701bd928c70a42eee5ea47/research/collatz-narrow-three-copy-exact-checkpoint-schedules-1024.md) need nineteen. The class-only question is genuinely different from whole-board identification: **the two tasks both need sixteen at 1,024 scales, but first diverge at 21 scales.** For 42 ordered boards, alternating class needs exactly nine reads, while the full location needs ten. Both use only the physical threshold cells already constructed.

At fixed depth, the following maxima count ordered boards; for actual rails take the largest even entry, because each scale supplies two consecutive boards.

| Depth | Full location | Alternating class |
|---:|---:|---:|
| 1–2 | 1 | 1 |
| 3–4 | 2 | 2 |
| 5 | 4 | 4 |
| 6 | 7 | 7 |
| 7 | 12 | 12 |
| 8 | 22 | 22 |
| 9 | 40 | 42 |
| 10 | 76 | 78 |
| 11 | 142 | 146 |
| 12 | 268 | 272 |
| 13 | 500 | 510 |

## Exactly when one boundary can replace two

While an honest interval remains possible, record the lengths ((l,a,r)) of its left spent-lie flank, honest interval and right spent-lie flank. They are consecutive in the underlying order: a one-lie survivor on either side cannot skip a closer site, because the number of violated bounds only rises going farther away. If the honest interval is lost, the surviving set can instead have **two separated intervals**, and its alternating-class word can have two adjacent surviving entries with the same desired answer at their junction. This is the only extra economy over full location in that clean phase. Search the class *runs* instead of candidate locations.

More explicitly, cut inside the left spent-lie flank after k of its l entries. One response retains ((l-k,a,r)). The other has a spent-lie set consisting of those k entries and the a honest entries, now also spent. There is a gap of length l−k between these pieces. The clean whole-location cost is (lceil\log_2(k+a)\rceil); the clean class cost is (lceil\log_2(k+a-I)\rceil), where I is one precisely when k>0 and l−k is odd. Indeed the junction's two parities then agree and a single run covers both. The right-flank formula is symmetric. A threshold **cannot** certify a genuinely two-sided interval with one bit if alternatives remain on both sides, but it can exploit this logical merger once a lie is forced. No extra nonmonotone cell is assumed. This replaces the checkpoint repair by a dynamic one rather than relabeling the two separate boundary checks.

A cut through the honest interval after u honest entries gives states ((l,u,a-u)) and ((u,a-u,r)). As u increases, the first gets harder (some labels are promoted from spent to honest on the same support), while the second gets easier. Determine the greatest feasible u for the first by binary search, and then test the second. For exterior cuts it suffices to try the largest k on each side for which the clean branch fits, since the continuing branch then has the fewest survivors. These monotonicities are set inclusions on feasible lie histories, not guesses from the sizes.

The exact recurrence never uses the full-identification sphere bound as a lower bound on class-only queries. For class-only it uses only the trivial bound of at most two possible boards per terminal transcript (one per surviving monochromatic interval), plus the explicit recurrence. A boundary answer may be cached after three independent copies by [the majority argument](https://github.com/eliottcassidy2000/math/blob/1a8e901fd655b2e12a32cbbb1c161fad009aeb3f/research/collatz-consecutive-rail-exact-one-lie-threshold-budgets.md#exactly-three-physical-copies-per-cut-suffice). The replay tests all boards and every physical lie position at the highlighted sizes, so no unavailable fourth cell is bought by the state compression. A link to the literal arithmetic chart and its factor coordinates is in [the narrow-rail construction](https://github.com/eliottcassidy2000/math/blob/f1eea605a07f8db81b82222193204bc3b6319fae/research/collatz-narrow-crop-checkpointed-one-lie-threshold-search.md). This is exact location/classification on those exceptional comparison banks, not Collatz descent.

```js
function make(binaryClass=false) {
 const M=new Map(); let calls=0;
 const key=(d,l,a,r)=>((d*32768+l)*32768+a)*32768+r;
 const rank=(l,a,r,k,yes)=>{
  const L=Math.min(l,k),U=Math.max(0,Math.min(a,k-l)),R=Math.max(0,k-l-a);
  if(yes){if(U)return [L,U,a-U+R];return [L+a,0,R];}
  if(a-U)return [l-L+U,a-U,r-R];return [l-L,0,U+r-R];
 };
 function solve(d,l,a,r){
  calls++;const n=l+a+r;if(n<=1)return 0;if(!a)return n<=2**d?(n>>1):-1;
  if(d===0||(!binaryClass&&(d+1)*a+l+r>2**d)||n>2**(d+1))return -1;
  if(l>r){const t=solve(d,r,a,l);return t<=0?t:n-t;}
  const h=key(d,l,a,r);if(M.has(h))return M.get(h);
  const cap=2**(d-1);
  const mx=x=>{let z=Math.min(x,cap-a);if(binaryClass&&z>=0&&z<x&&((x-z-1)&1))z++;return z;};
  const klo=mx(l),khi=mx(r);
  let low=0,high=a;
  while(low+1<high){const mid=(low+high)>>1;if(solve(d-1,l,mid,a-mid)>=0)low=mid;else high=mid;}
  if(low>0&&solve(d-1,low,a-low,r)>=0){M.set(h,l+low);return l+low;}
  if(klo>0&&solve(d-1,l-klo,a,r)>=0){M.set(h,klo);return klo;}
  if(khi>0&&solve(d-1,l,a,r-khi)>=0){M.set(h,n-khi);return n-khi;}
  M.set(h,-1);return -1;
 }
 return {solve,rank,info:()=>[M.size,calls]};
}
function replay(F,mode,n,d,z,lie){
 let q=0,V=[[0,n-1,0]], bound=new Map(), steps=0;
 while(true){
  if(++steps>d+1)throw Error("too many virtual steps");
  if(!V.some(([a,b])=>a<=z&&z<=b))throw Error("lost true site");
  const n0=V.reduce((s,[a,b])=>s+b-a+1,0);
  if(n0===1)return q;
  const honest=V.findIndex(([, ,j])=>j===0);
  let r;
  if(honest<0){
   const join=mode&&V.length===2&&(V[0][1]&1)===(V[1][0]&1);
   const runs=n0-(join?1:0);
   if(runs===1)return q;
   r=runs>>1;
   if(join&&r>=V[0][1]-V[0][0]+1)r++;
  } else {
   const [a,b]=V[honest];
   const l=V.slice(0,honest).reduce((s,[x,y])=>s+y-x+1,0),u=V.slice(honest+1).reduce((s,[x,y])=>s+y-x+1,0);
   r=F.solve(d-steps+1,l,b-a+1,u);
  }
  if(r<=0||r>=n0)throw Error("bad rank");
  let k;for(const [a,b] of V){const m=b-a+1;if(r<m){k=a+r;break;}r-=m;}
  if(k===undefined)throw Error("no cut");
  let B=bound.get(k)??[];if(B.length<3){B.push((z<k)!=(++q===lie));bound.set(k,B);}
  const ans=B.length===3?(+B[0]+ +B[1]+ +B[2]>=2):B.at(-1);
  // On the third physical read we must pass the physical bit, not replace it.
  // Track virtual visits separately: the first three consume distinct cells.
  const vKey=k+n,nv=(bound.get(vKey)??0)+1;bound.set(vKey,nv);
  const report=nv<=3?B[nv-1]:ans;
  let N=[];
  const push=(a,b,j)=>{if(a>b||j>1)return;let x=N.at(-1);if(x&&x[1]+1===a&&x[2]===j)x[1]=b;else N.push([a,b,j]);};
  for(const [a,b,j] of V){push(a,Math.min(b,k-1),j+(report?0:1));push(Math.max(a,k),b,j+(report?1:0));}
  V=N;
 }
}
const expect=[[1,1,1],[2,1,1],[3,2,2],[4,2,2],[5,4,4],[6,7,7],[7,12,12],[8,22,22],[9,40,42],[10,76,78],[11,142,146],[12,268,272],[13,500,510]];
for(const [d,a,b] of expect)for(const [mode,n] of [[false,a],[true,b]]){const f=make(mode);if(f.solve(d,0,n,0)<0||f.solve(d,0,n+1,0)>=0)throw Error("capacity");}
for(const [n,mode,d] of [[42,true,9],[42,false,10],[2048,true,16],[2048,false,16]]){
 const f=make(mode);if(f.solve(d-1,0,n,0)>=0||f.solve(d,0,n,0)<0)throw Error("depth");
 let max=0;for(let z=0;z<n;z++)for(let t=0;t<=d;t++)max=Math.max(max,replay(f,mode,n,d,z,t));
 if(max!==d)throw Error("physical replay");
}

```
