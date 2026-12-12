# The exact order-87 fixed read table at and beyond one lane

This is the fixed-bank companion to [Littlewood's order-87 menu theorem](https://github.com/eliottcassidy2000/math/commit/d1462eae2f50be17312f5e798a793f67e21a8e13), not the earlier single-ring problem. The physical order uses sixteen segment residues with m columns each and four lanes of length L=16m. An even route uses opposite segments i,i+8, and similarly for odd routes. Distance is the weakest of the four even routes plus the weakest of the four odd routes. A route score is the sum of its segments' minimum surviving complete antipodal-pair counts over their columns.

For every m≥2, the following are exact **fixed-bank probe budgets**, in units of m. The burst start is known when decoding, but the probes are fixed in advance.

| Burst L+r | Distance 1 | Distance 2 | Distance 3 | Distance 4 |
| --- | ---: | ---: | ---: | ---: |
| r=0 | 16 | 32 | 48 | 64 |
| r=1 | 32 | 48 | 64 | impossible |
| 2≤r≤8 | 32 | 64 | impossible | impossible |
| r=9 | 64 | impossible | impossible | impossible |
| r≥10 | impossible | impossible | impossible | impossible |

Thus on the literal 128-site board, correcting one wrong read costs **96** probes at 32 erasures and **128** at 33. With no wrong reads, 64 probes suffice through 40 erasures; 41 requires 128.

## The local even–odd route bound

The total distance is at least d iff **every** even–odd route pair has combined score at least d. We lower bound the cost of such a pair (four distinct segments) and sum over any matching between the four routes of each parity.

A segment can be dead, full (all 4m probes), or partial. Useless isolated probes do not increase any score. Fit a fixed start column, then rotate its lane: a live full segment contributes one after a lane-length burst; a partial segment contributes at most one on at most half the lane phases. A partial segment with k singleton-pair columns can even be eligible on at most m−k+1 of the m start columns at a fixed **different** residue. This is the [cyclic-cut lemma](https://github.com/eliottcassidy2000/math/commit/4d06cb3b1b2b127cfe20e43bcc7814c06d98b5eb): advancing one cut step flips one column, and among singleton columns the changes can agree only before the first or after the last flip, in one cyclic gap. Consequently, if a live partial segment is eligible at all start columns of a different residue, it has one singleton column and costs 4m−2 probes.

* At r=0, average the score of any even–odd pair over the four lane phases. Full segments cost 4m for a contribution of one; partial segments cost at least 2m for an average contribution of at most one half. Thus the pair costs at least 4md.
* At r=1 and distance one, two full segments already cost 8m. If there is only one full segment, choose its killed residue; at least two partials are then needed to cover the phases, also costing at least 8m in total. Without full segments, four partials cost at least 8m. If there are just three, killing any one leaves two partials, and both must be eligible at every start column for that residue. They each cost 4m−2, so the total is at least 12m−6≥8m. Fewer partials cannot suffice.
* At r=1 and distance two, fewer than two full segments cannot suffice: kill a full one if it exists; three partials average at most 1.5. With precisely two full segments, killing one forces both other segments to be fully eligible at every cut of that residue, costing at least 8m+2(4m−2)≥12m. Three full segments cost 12m.
* At r=1 and distance three, any nonfull segment leaves a failure: kill a full segment if possible and the remaining three must contribute one on every phase, which a nonfull one cannot do. If there is no full segment the average bound already fails. Thus all four must be full.

These lower bounds are attained at r=0 by reading full segments so each route in one or both parity groups contributes its chosen target strength (0,1,2). At r=1, for d=1 read all eight segments of one parity. For d=2 add one full segment per route of the other parity. If the kill is in the complete parity, the other group still contributes one; if in the other parity, the complete one contributes two. For d=3 read all segments.

## Beyond the first jump

For 2≤r≤8, every doubled interval includes both parities, so both groups are capped at one. To attain two, every route must always have one surviving segment. For each chosen segment s, start at residue s+1; if r<8 one can instead choose a window of length r that begins at s+8. These choices kill the opposite segment without killing s. At that start, rotate lanes so that any missing read at s would destroy its remaining pair. Hence every segment is full. For distance one, monotonicity gives the r=1 lower bound, and the full parity bank attains it since no opposite pair can be killed together at r≤8.

At r=9, an interval starting at s+1 kills an opposite pair of the parity other than s's (its first and last residues), and also kills s+8 but not s. Thus the other group contributes zero, and the sole viable segment of the route containing s must succeed on every phase. Again all segments must be full. The full bank attains distance one at every start. At r=10 any length-ten doubled interval contains an opposite pair of each parity, so the score is zero. These are code bounds, not an arithmetic exclusion of any height branch.

## Independent small-board exact replay

This finite check uses a different method: with m=2 there are ten effective read states per segment (all dead states can be replaced by zero, and each other state uses one or both pairs in each column). Compute each route's 64-bit threshold masks. An even–odd pair satisfies the distance requirement iff, for every threshold split, the two corresponding masks cover all starts. Enumerate the eight-route choices using monotone dominance, arc consistency, and their additive price lower bounds. This verifies the complete feasible table at m=2; the proof above covers all m≥2.

```js
const all=(1n<<64n)-1n;
const col=(x,i,t,b)=>{const hit=j=>(j-t+128)%128<b;
 return +!!(x&1&&!hit(i)&&!hit(i+64)) + +!!(x&2&&!hit(i+32)&&!hit(i+96));};
const states=[0,...[1,2,3].flatMap(x=>[1,2,3].map(y=>x+4*y))];
const wt=[0,2,2,4];
function bank(b,d){
 const S=Array.from({length:16},(_,i)=>states.map(v=>{
  const A=Array.from({length:64},(_,t)=>Math.min(col(v&3,i,t,b),col(v>>2,i+16,t,b)));
  return [A,wt[v&3]+wt[v>>2],v];
 }));
 const R=Array.from({length:8},(_,j)=>{
  const by=new Map();
  for(const [a,ca,sa] of S[j])for(const [b,cb,sb] of S[j+8]){
   const ms=Array.from({length:4},(_,l)=>a.reduce((x,a,i)=>(a+b[i]>=l?x|1n<<BigInt(i):x),0n));
   const key=ms.join();
   if(!by.has(key)||by.get(key).c>ca+cb)by.set(key,{ms,c:ca+cb,sa,sb});
  }
  return [...by.values()].filter((x,_,A)=>!A.some(y=>y!==x&&y.c<=x.c&&x.ms.every((m,k)=>(m&y.ms[k])===m))).sort((a,b)=>a.c-b.c);
 });
 const ok=(a,b)=>Array.from({length:d},(_,j)=>(a.ms[j+1]|b.ms[d-j])===all).every(Boolean);
 function bits(a){const x=[];while(a){const b=a&-a;a^=b;x.push(B.get(b));}return x;}
 const B=new Map(Array.from({length:128},(_,i)=>[1n<<BigInt(i),i]));
 const cross=R.map((S,i)=>R.map((T,j)=>S.map(s=>(i-j)%2?T.reduce((m,t,k)=>ok(s,t)?m|1n<<BigInt(k):m,0n):0n)));
 const domains=R.map(S=>(1n<<BigInt(S.length))-1n);let cap=129, best=null,visits=0;
 function solve(D){
  visits++;if(visits>2e6)throw Error("cap recursion");
  let changed=true;
  while(changed){
   changed=false;
   for(let i=0;i<8;i++){
    let keep=D[i];const I=bits(D[i]);
    for(const k of I)for(let j=(i+1)%2;j<8;j+=2)if(!(D[j]&cross[i][j][k])){keep^=1n<<BigInt(k);break;}
    if(!keep)return;if(keep!==D[i]){D[i]=keep;changed=true;}
   }
  }
  let sum=0, at=-1,min=Infinity, selected=[];
  for(let i=0;i<8;i++){
   const x=bits(D[i]);sum+=R[i][x[0]].c;selected.push(x[0]);
   if(x.length>1&&x.length<min){at=i;min=x.length;}
  }
  if(sum>=cap)return;
  if(at<0){cap=sum;best=selected.map((k,j)=>[R[j][k].sa,R[j][k].sb]);return;}
  for(const k of bits(D[at])){const Q=D.slice();Q[at]=1n<<BigInt(k);solve(Q);}
 }
 solve(domains);return {b,d,cap,best,visits,states:R.map(s=>s.length)};
}
for(let r=0;r<=9;r++)for(let d=1;d<=4;d++){
 if(d===4&&r>0||d===3&&r>1||d===2&&r>8)continue;
 const q=bank(32+r,d);
 const expect=r===0?32*d:r===1?32*(d+1):d===1&&r<=8?64:128;
 if(q.cap!==expect)throw Error('budget'); console.log(q);
}
```
