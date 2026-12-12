# Sharp contiguous-erasure thresholds for the cap-18 winding bit

The [four-hub phase model](https://github.com/eliottcassidy2000/math/commit/e892c20f9e49361b85fd782e2f49c123a7f6535e) and [arbitrary-mask winding distance](https://github.com/eliottcassidy2000/math/commit/417dad4010a24efcf017a1ba1b2daeef37097b5d) give a different problem when the erased sites form one contiguous run in the **literal time coordinates**. The basic threshold is one whole lane (32 sites). At that threshold the exact budget to preserve inter-sector distance \(d=1,2,3,4\) is \(32d\). An extra erased site makes the distance-3 budget jump from 96 to all 128 probes. Two extra sites make distance 3 impossible.

Suppose there are \(m\) columns per side, so a lane has \(L=4m\) sites and the whole period has \(4L\) sites. A cyclic burst of length \(b\) erases \(b\) consecutive **site indices**, whether probed or not; the mask is known after erasure. The two pairs in each column are lanes \(\{0,2\}\) and \(\{1,3\}\). Before or after a burst the distance contributed by a side is the minimum, over its columns, of the number of complete read pairs in that column (0, 1 or 2). Add the four side contributions for total inter-sector distance. With \(f\) adversarial flips elsewhere, recovery is possible exactly at distance at least \(2f+1\).

## A one-lane burst: exact budget and equality banks

At length \(L\), exactly one lane entry in every column is erased. A complete side therefore contributes exactly one after every burst.

For a side with baseline contribution one, fix any column with exactly one complete read pair. Distance after the burst is at most one if this particular pair survives and zero if it does not. Its two positions are antipodal, each is hit by \(L\) of the \(4L\) possible burst starts, and the two hit events are disjoint. Consequently this side's mean contribution over burst starts is at most \(1/2\). For baseline contribution zero it is always zero. Thus if baseline total distance is \(D_0\), the mean after a uniform burst start is at most \(D_0/2\). In order to guarantee \(d\) at every start, we must have \(D_0\ge2d\). Baseline distance \(D_0\) costs at least \(2mD_0\) reads: a contribution of one requires two reads per column, and a contribution of two requires four. The lower bound is \(4md\), attained by filling exactly \(d\) complete sides.

For \(m\ge2\) those are the **only** optimum-size banks. Equality in baseline cost uses exactly one pair per column on any baseline-one side. Erasure sets of read pairs in two different columns are distinct: modulo the antipodal period \(2L\), the hit starts form a single cyclic interval of length \(L\), whose endpoint is the position of that pair modulo \(2L\). Different columns give different endpoints. The probability that both pairs survive is strictly less than \(1/2\), so the mean inequality would be strict on a baseline-one side. Thus an optimum has no partial sides and has exactly \(d\) full sides.

## One to four sites beyond a lane

For \(b=L+r\), \(1\le r\le4\), exactly \(r\) consecutive column indices modulo \(L\) are hit twice, in two successive lanes. These columns occur on distinct sides. A double hit uses one site from each pair, so each of those \(r\) sides contributes zero even with all sites read. Each other side contributes at most one. Full read attains \(4-r\) at every start, and a larger burst cannot improve it.

For \(r=1,2,3\), **all \(16m\) sites are necessary to attain the maximum distance \(4-r\)**. Take any unprobed site in side \(s\). Pick a burst start modulo \(L\) whose block of \(r\) doubled columns avoids side \(s\); this is possible since \(r<4\). In the unprobed site's column there is now exactly one hit. Shift the start by a multiple of \(L\) to put the hit in the *other* pair of that column. Then neither pair is completely read there, and this additional side drops out. So the guarantee falls below \(4-r\).

For the literal 128-site board this yields:

| Known burst | Maximum distance | Smallest bank attaining that maximum |
|--:|--:|--:|
| 32 | 4 | 128 |
| 33 | 3 | 128 |
| 34 | 2 | 128 |
| 35 | 1 | 128 |
| 36 or more | 0 | winding is undecodable |

With one extra adversarial bit flip, the sharp budgets at burst lengths 32 and 33 are respectively 96 and 128, and length 34 is impossible. These results concern the phase code only, not the prime wheel, the nonlinear height requirement, or prime occurrence.

## Exact replay

The replay checks all requested starts, every possible single missing probe for the full-bank necessity controls, and for \(m=1\) all \(2^{16}\) banks. The proof above applies to arbitrary \(m\).

```js
function distances(m,bank,b){
 const L=4*m,N=4*L, out=[];
 for(let i=0;i<N;i++){
  const hit=j=>(j-i+N)%N<b, has=j=>+Boolean(bank[j]&&!hit(j));
  let d=0;
  for(let s=0;s<4;s++){
   let x=2;for(let j=s;j<L;j+=4)
    x=Math.min(x,(has(j)&&has(j+2*L))+(has(j+L)&&has(j+3*L)));
   d+=x;
  }
  out.push(d);
 }
 return out;
}
const make=(n,f)=>Array.from({length:n},(_,i)=>f(i));
for(let m=1;m<=16;m++){
 const L=4*m,N=4*L;
 for(let d=1;d<=4;d++)
  if(distances(m,make(N,i=>i%4<d),L).some(x=>x!==d))throw Error("complete side");
 for(let r=1;r<=4;r++){
  if(distances(m,make(N,()=>1),L+r).some(x=>x!==4-r))throw Error("full bank");
  if(r<=3)for(let j=0;j<N;j++)
   if(Math.min(...distances(m,make(N,i=>i!==j),L+r))>=4-r)throw Error("missing bit control");
 }
}
const m=1,L=4,N=16;
const min=Array.from({length:5},()=>Array(5).fill(Infinity));
for(let n=0;n<(1<<N);n++){
 const A=make(N,i=>(n>>i)&1),w=A.reduce((a,b)=>a+b,0);
 for(let r=0;r<=4;r++){
  const d=Math.min(...distances(m,A,L+r));
  for(let t=1;t<=d;t++)min[r][t]=Math.min(min[r][t],w);
 }
}
if(min[0].slice(1).join()!=="4,8,12,16")throw Error("small minimum");
for(let r=1;r<=3;r++)if(min[r][4-r]!==16)throw Error("small full necessity");
console.log({small:min.map(x=>x.map(v=>Number.isFinite(v)?v:null))});```
