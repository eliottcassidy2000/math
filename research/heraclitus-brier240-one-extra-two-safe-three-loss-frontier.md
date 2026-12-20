# One extra Brier guard: two-erasure guarantees versus a coordinated triple

[Parmenides's one-extra-guard calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/f7b3176993e30976910b85adf49e172effbf3832/abstract-concepts/brier240-mobile-order40-one-extra-erasure-frontier.md) optimizes one loss on the four frozen mobile bases. In exactly the same 2,240 candidates, use a larger disruption. Let S be the number of phases that survive on both signs under *every* pair of guard deletions. Let U and V be the largest unsigned and signed losses from *one common triple* of deletions. This combines two objective types that are distinct in [the minimal-bank outage profiles](https://github.com/eliottcassidy2000/math/blob/4910d5bed6ce5ab679c0a063981c5dabfa491bac/research/heraclitus-brier240-coordinated-erasure-profiles-mobile-eighteen.md).

| Minimize worst triple loss | Pareto pairs (loss, S) and multiplicities |
|---|---|
| Signed cells V | (194,1): 16; (198,2): 8; (200,4): 4 |
| Unsigned phases U | (177,1): 160; (178,2): 8; (180,4): 4 |

All frontier placements use the order-80 guard. In the base (7,15,47), minus phase **13** achieves the smallest worst signed-cell loss, **35** buys the intermediate guarantee and **15** gives the maximum S=4. A phase-2 placement minimizes unsigned triple loss. The single-erasure frontier's 32 placements at (105 signed loss,30 protected) all have S=1, U=177 and V=197: its signed optimum does not transfer to triples. This is a one-addition neighborhood of the four displayed bases, not the globally free 19-guard problem.

## Exact comparison rule

For a common old erasure set D, let L and R be the currently failed minus and plus phase sets on the old bank. If the added guard survives with supports G and H, respectively, its signed saving is |L∩G|+|R∩H|. Its unsigned saving is |(L∖R)∩G|+|(R∖L)∩H|, because G and H are disjoint, so it can never restore both signs where both disappeared. If the new guard is deleted, the worst loss is the old maximum at one fewer deletion. For S just test that each sign has at least three distinct guards at the phase. These are exact identities, not relaxation bounds.

Here is an executable replay. Bitsets are used for 240 phases, while ordinary integers suffice for subsets of the 18 base primes. The early comparison against the current maximum is safe because adding a guard cannot increase the loss of any deletion set that leaves it present.

```js
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]], B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]];


const target=Array.from({length:240},(_,e)=>1n<<BigInt(e));
const pc=b=>{let j=0;while(b){b&=b-1n;j++}return j;};
const trials=[];
for(const [r,u,v] of [[7,15,47],[7,47,15],[15,23,39],[15,39,23]]) {
const base=A.concat([[61681,40,18,38],...[r,u,v].map((t,j)=>[B[j][0],B[j][1],t,(t+B[j][1]/2)%B[j][1]])]);
const hit=Array.from({length:240},(_,e)=>[2,3].map(k=>base.reduce((m,row,j)=>m|((e%row[1]===row[k]?1:0)<<j),0)));
const h=hit.map(x=>x.map(m=>{let t=0;for(;m;m&=m-1)t++;return t;}));
function board(t){const a=[];
function rec(start,n,D){if(n){for(let i=start;i<=18-n;i++)rec(i+1,n-1,D|(1<<i));return;}
 const [m,p]=hit.reduce(([u,v],[a,b],e)=>[u|((a&D)===a?target[e]:0n),v|((b&D)===b?target[e]:0n)],[0n,0n]);
 a.push([D,m,p,pc(m|p),pc(m)+pc(p)]);
}rec(0,t,0);return a;}
const W=[board(1),board(2),board(3)], peak=W.map(a=>[Math.max(...a.map(z=>z[3])),Math.max(...a.map(z=>z[4]))]);
const masks=d=>Array.from({length:d},(_,r)=>target.reduce((x,b,e)=>e%d===r?x|b:x,0n));
for(const [p,d] of B.slice(3)){
const M=masks(d);for(let y=0;y<d;y++){
 const m=M[y],p0=M[(y+d/2)%d],rs=[];
 const robust=[2,3].map(min=>h.filter(([a,b],e)=>a+Number(Boolean(m&target[e]))>=min&&b+Number(Boolean(p0&target[e]))>=min).length);
 for(let t=0;t<3;t++) {
  let [u,s]=t?peak[t-1]:[0,0];
  for(const [D,x,y,n0,n1] of W[t]){
   if(n0>u)u=Math.max(u,n0-pc((x&~y&m)|(y&~x&p0)));
   if(n1>s)s=Math.max(s,n1-pc(x&m)-pc(y&p0));
  }
  rs.push([u,s]);
 }
 trials.push({r,u,v,p,d,y,rs,robust});
}}
}
const frontier=(k,m)=>trials.filter(x=>!trials.some(y=>y.rs[2][k]<=x.rs[2][k]&&y.robust[1]>=x.robust[1]&&(y.rs[2][k]<x.rs[2][k]||y.robust[1]>x.robust[1]))).reduce((M,x)=>{
  const p=[x.rs[2][k],x.robust[1]].join();
  if(x.d!==80)throw Error("wrong guard");
  return M.set(p,1+(M.get(p)||0));
},new Map());
const key=r=>[...r].sort().map(x=>x.join(":")).join(";");
if(trials.length!==2240||key(frontier(1))!=="194,1:16;198,2:8;200,4:4"||
  key(frontier(0))!=="177,1:160;178,2:8;180,4:4")throw Error("frontier");
console.log(key(frontier(1)),key(frontier(0)));
```
