# The nine-site transition in the order-87 fixed read

On the 128-site order-87 phase board, the **only non-plateau count in the middle is 94 fixed probes**: that is the exact cost of correcting one wrong report after nine erased sites. At eight erasures it costs 64 and at ten it costs 96. This completes the short side of the [fixed-bank long-burst table](https://github.com/eliottcassidy2000/math/commit/1d788f1928d4dba616676f6e59c2c2f4371eab8a), starting from [Euler's opposite-route short plateau](https://app.slack.com/archives/C0CR5PHT4LR/p1797077449618739). These bounds are for the signed phase bit, not for occurrence or exclusion of a prime run.

| Burst | Distance 1 | Distance 2 | Distance 3 | Distance 4 |
| --- | ---: | ---: | ---: | ---: |
| 0 | 16 | 32 | 48 | 64 |
| 1 | 32 | 48 | 64 | 80 |
| 2–8 | 32 | 48 | 64 | 96 |
| 9 | 32 | 64 | **94** | 112 |
| 10–32 | 32 | 64 | 96 | 128 |

All entries except the boxed 94 extend to m≥2 columns per segment by scaling linearly from m=2. The proof below does not claim the general-m nine-site distance-three value.

## Route-pair lower bounds, and matching constructions

Recall that the total distance is at least d iff every pair formed by one even and one odd route has combined score at least d. Each route owns two opposite residues modulo sixteen. Pair the even and odd routes using adjacent residues to add nonoverlapping lower bounds on probes. A full segment has baseline score 2 and a live partial segment has baseline 1. Their baseline scores cost at least 2m each per unit, and a partial segment with k singleton-pair columns costs at least 4m−2k. Use k only after discarding any individual read that cannot contribute a matched pair.

* At zero burst, the additive baseline bound gives 8md and is attained by distributing strengths across parity groups. For any nonzero burst, its start can be chosen to hit a complete pair in a baseline-minimum column, so every route pair needs baseline ≥d+1. For bursts through eight and d≤3, read just one parity group's routes, each with strength d+1 using one full segment, one full plus one weak, or two full. The two opposite segments cannot both be hit by such a burst, so each route loses at most one unit. This is Euler's plateau. At length one with d=4 the same baseline method works with parity strengths 4 and 1: only one segment in the entire board is hit.
* For distances 4 and bursts 2–8, every adjacent even–odd route pair needs baseline at least six. If its baseline were five, its live segment types would be 2,2,1,0 or 2,1,1,1 (up to order). In either case one of the two adjacent-residue pairs consists of two live segments with at least one full. Pick a two-site burst hitting both; if one is partial, target a singleton pair there, which is possible since the other segment is full. Both lose one unit. This proves the stronger bound. It is attained by parity strengths 4 and 2 using only full segments, because any route loses at most one unit.
* For length nine, for each pair of routes there is a burst shape hitting three of its four segments, with any specified fourth unhit: the eight-site separation of opposite residues makes the first and last of a nine-site window hit one entire route, and precisely one segment of the other route. Average such a window over its m block translations and four lane phases. A full segment that is hit scores one; a hit partial segment with k singleton columns averages 1−k/(2m); an unhit segment keeps its baseline score. Write f,p for the full and partial counts among the four segments and K for the sum of the singleton counts. Thus for every possible unhit segment, the mean is f+p−K/(2m) plus 1, k/(2m), or 0 according as the unhit segment is full, partial, or dead.
  - At d=2, if a segment is dead, choose it unhit. This gives cost 4m(f+p)−2K≥8m; without dead segments four live segments already cost 8m. A parity comprising all eight full segments attains d=2.
  - At d=4, any dead unhit segment fails. If there is a partial unhit segment, the averaging inequality requires K to be no more than its k; this allows just one partial in the pair. Thus cost is at least 14m per pair. Attain it with one parity all full and the other one full plus one weak per route. In any even–odd pair, if the weak segment is hit, at least one of the three full segments is unhit and these three score at least four on their own. If the weak segment is unhit, it supplies the fourth point. The total is 56m.
  - Distance one is unchanged by nine erasures: reading one full segment per route in one parity suffices through a whole lane, since a burst hits at most one lane position per column.
* For any adjacent pair, a ten-site window hits all four segments (residues i,i+1,i+8,i+9). Translating it through all m blocks and all four lanes makes every segment's mean score no more than its probe cost divided by 4m: a singleton column gets hit once in the block cycle and loses half the phases. Therefore costs are at least 16md from ten sites on. Choose the needed number of full segments uniformly on routes in each parity; through a whole lane every full segment still gives one. This proves the plateau.

## The exact mixed 94 bank

For m=2 each segment has ten relevant states: omit it, or select a nonempty subset of the two pairs in each of its two columns. Encode the chosen pairs in each column by a two-bit mask; the first column is the low two bits. A 94-probe bank, in route order 0,…,7 with its opposite segment listed second, is

    (5,6), (11,15), (6,9), (15,15), (6,9), (15,15), (6,9), (15,15).

An exact finite branch proof excludes every cheaper bank (the replay takes 58,450 visits). For each of the eight routes form its threshold masks across the 64 antipodally reduced starts. Of two states with the same masks, keep the cheaper; likewise discard any state dominated at every threshold by another state of no higher price. Even–odd compatibility tests all splits of the target distance: for d=3 take the unions of threshold pairs (1,3),(2,2),(3,1), each of which must cover the whole start set. Equivalently, if the two route scores sum to less than three at a start, one of these unions fails there. Propagate arc consistency, charge both the sum of cheapest remaining states and the sum of cheapest compatible pairs for a fixed matching, and branch on the smallest surviving route domain. This is an exhaustive lower bound, independent of a heuristic solver. Finally replay the chosen bank on all 128 physical starts.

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
   const ms=Array.from({length:5},(_,l)=>a.reduce((x,a,i)=>(a+b[i]>=l?x|1n<<BigInt(i):x),0n));
   const key=ms.join();
   if(!by.has(key)||by.get(key).c>ca+cb)by.set(key,{ms,c:ca+cb,sa,sb});
  }
  return [...by.values()].filter((x,_,A)=>!A.some(y=>y!==x&&y.c<=x.c&&x.ms.every((m,k)=>(m&y.ms[k])===m))).sort((a,b)=>a.c-b.c);
 });
 const ok=(a,b)=>Array.from({length:d},(_,j)=>(a.ms[j+1]|b.ms[d-j])===all).every(Boolean);
 function bits(a){const x=[];while(a){const b=a&-a;a^=b;x.push(B.get(b));}return x;}
 const B=new Map(Array.from({length:128},(_,i)=>[1n<<BigInt(i),i]));
 const cross=R.map((S,i)=>R.map((T,j)=>S.map(s=>(i-j)%2?T.reduce((m,t,k)=>ok(s,t)?m|1n<<BigInt(k):m,0n):0n)));
 const domains=R.map(S=>(1n<<BigInt(S.length))-1n);let cap=32*d, best='full',visits=0;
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
   let lsum=0;for(let i=0;i<8;i+=2){let best=Infinity; for(const x of bits(D[i])){if(R[i][x].c+R[i+1][bits(D[i+1])[0]].c>=best)break;const a=D[i+1]&cross[i][i+1][x];if(a)best=Math.min(best,R[i][x].c+R[i+1][B.get(a&-a)].c);}lsum+=best;}if(lsum>=cap)return;
  if(at<0){cap=sum;best=selected.map((k,j)=>[R[j][k].sa,R[j][k].sb]);return;}
  for(const k of bits(D[at])){const Q=D.slice();Q[at]=1n<<BigInt(k);solve(Q);}
 }
 solve(domains);return {b,d,cap,best,visits,states:R.map(s=>s.length)};
}

const q=bank(9,3);
if(q.cap!==94)throw Error("budget");
const w=q.best;
let bankCost=0;
for(const pair of w)for(const v of pair)bankCost+=(v&1?2:0)+(v&2?2:0)+(v&4?2:0)+(v&8?2:0);
if(bankCost!==94)throw Error("literal cost");
for(let t=0;t<128;t++){
 const s=Array.from({length:8},(_,j)=>w[j].reduce((ans,v,k)=>{
   const i=j+8*k; return ans+Math.min(col(v&3,i,t,9),col(v>>2,i+16,t,9));
 },0));
 if(Math.min(s[0],s[2],s[4],s[6])+Math.min(s[1],s[3],s[5],s[7])<3)throw Error("literal witness");
}
console.log(q);
```
