# The main report plus the original satellite guard costs exactly ceil(7D/2)

Take the [main collar's full cap report](https://github.com/eliottcassidy2000/math/blob/d25b6ac769b56036d441fa1b5100c57db0bfd12a/research/weil_gilbreath_mixed_collar_raw_counts_exact_noisy_price.md), and add the yes/no question whether all 14 cells of the **original staggered satellite guard** pass. This is not the pair of horizontal satellite-panel verdicts in [the joint interval study](https://github.com/eliottcassidy2000/math/blob/f7f99fde78e6e2eb2ad31d1c924a5c2335d573b7/research/ramanujan_gilbreath_main_satellite_joint_interval_sum_price.md). Use the same supplied height model: main toggles are at offsets 44,48,50, with nuisance 46, and the original satellite template passes exactly when the height at 98 is 4 under the [supplied satellite 0/4 fiber](https://github.com/eliottcassidy2000/math/blob/4dd0e6f565f0a4cc51adb76466104dfec72d3a43/research/gilbreath_248_satellite_exact_guard_cost_without_height_mark.md). In particular the satellite site 95 can vary without changing the requested guard verdict.

For \(e\) wrong replies and \(s\) erasures let \(D=2e+s+1\). With repeats allowed, the exact fixed price is **\(\lceil 7D/2\rceil\) contiguous raw sums**. That is 4 clean, 7 with one erasure, or 11 with one wrong reply. The clean price remains 4 adaptively. An interval may cross between packets. Despite that permission, the optimum is the separate sum of the two fixed budgets.

## Seven collision witnesses

Pin every other variable; keep ordered upper-height indicators at offsets \((44,46,48,50,95,98)\), encoded using the least significant bit first. A raw interval sum then reduces to the sum on one contiguous subset of these six indicators. The main report takes three classes
\[
 (0,1,2,2,1,2,1,2)
\]
on the three active *flip* bits (invert the indicators at 48 and 50, where the actual height is 4). The satellite report is the indicator at 98. These seven pairs have distinct requested reports:
\[
 (0,1),\ (10,12),\ (4,8),\ (8,16),\ (16,32),\ (0,32),\ (1,2).
\]
Every nonempty contiguous sum separates **exactly two** of those pairs. Five comparisons are swaps of an upper indicator across adjacent sites, and the remaining two are singleton changes at the two ends. The swap across the second/third site is \((10,12)\), where the fourth site's value is shared. For an interval, the only separated swaps are those at its two boundaries; each missing outer boundary is replaced by the corresponding singleton change. Hence \(2N\ge7D\).

The matching upper bound uses Weil's \(\lceil5D/2\rceil\) main bank and repeats the singleton at 98 \(D\) times. These queries are supported on the original physical sites and work even with other nuisance variables unpinned. The little 64-row decision recursion below also rules out three adaptive clean sums. A different cost model, using a **15-cell revised satellite guard**, can make the satellite guard verdict uniformly safe over this fiber without checking 98: that trades a geometric guard cell for read information, not a cheaper proof of the original 14-cell verdict.

The [cross-fold seam card](https://github.com/eliottcassidy2000/abstract-structures/blob/e874ce0b3daffde25e65dcd6207b7483d48a7c51/concepts/cross-fold-seams/mixed-collar-slide-shared-height-flag.md) motivates keeping the mark that survives transport. For the lower bound, the [eight-million prefix-cut proof](https://github.com/eliottcassidy2000/math/blob/b2f271911b983ee7367fb05c918cba4433654906/research/gilbreath_eight_million_interval_counts_analytic_two_junction_obstruction.md) suggests charging an interval only at its endpoints, and the [fixed-endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c99df1a512543115f98d61c957557eac5aa013f4/abstract-concepts/fixed-endpoint-collars-and-marked-exception-addresses.md) predicts a role for a nuisance site that moves no requested verdict.

## Replay

~~~js
const A=Array.from({length:64},(_,i)=>i), Q=[];
const f=x=>{const b=i=>x>>i&1;return [0,1,2,2,1,2,1,2][b(0)+2*(1-b(2))+4*(1-b(3))]+4*b(5);};
for(let i=0;i<6;i++)for(let j=i;j<6;j++)Q.push(A.map(x=>{let s=0;for(let k=i;k<=j;k++)s+=x>>k&1;return s;}));
const W=[[0,1],[10,12],[4,8],[8,16],[16,32],[0,32],[1,2]];
if(!W.every(([a,b])=>f(a)!==f(b)))throw Error("witness reports");
if(!Q.every(q=>W.filter(([a,b])=>q[a]!==q[b]).length===2))throw Error("boundary count");
function ok(S,d){
 if(S.every(i=>f(i)===f(S[0])))return true;
 if(!d)return false;
 for(const q of Q){const M=new Map();for(const i of S){if(!M.has(q[i]))M.set(q[i],[]);M.get(q[i]).push(i);}
  if(M.size>1&&[...M.values()].every(T=>ok(T,d-1)))return true;}
 return false;
}
if(ok(A,3))throw Error("unexpected three-read tree");
~~~

## One wrong reply: seven adaptive sums for the full report, six for just the actual report

An exact minimax replay settles adaptivity for one wrong integer reply. **Seven adaptive sums** recover the complete main-window report and the original satellite guard verdict. **Six** decide whether the joint report equals its actual value. The lower bounds allow all intervals, including crossings, on the six-site pinned restriction used above. The upper bounds use only short intervals within offsets 44–50 and the singleton at 98, so they lift to the full supplied family without assuming additional sites are fixed. This fills the gap between the fixed eleven-read budget and the [six-read adaptive budget for the two-verdict report](https://github.com/eliottcassidy2000/math/blob/1e4b5c3ac9c047d06b229a287ba10ccd2631f097/research/gilbreath-248-main-staggered-descent-adaptive-six-noisy-counts.md). The equality test returns yes exactly for the actual **report**, not the exact actual tape.

**Replay model.** A node keeps disjoint sets \(A,B\) of hidden assignments compatible with zero wrong replies and one wrong reply. If the chosen interval's reported answer has truthful fiber \(F\), the two new sets are \(A\cap F\) and \((B\cap F)\cup(A\setminus F)\). Include the empty fiber to model any answer outside the truthful alphabet. A node is terminal iff the requested report is constant over \(A\cup B\) (or the equality predicate is constant for the actual-report test). The recursion tries each interval, requiring all possible nonempty successor states to succeed within the remaining depth. A query with an unchanged possible successor cannot improve the optimum, so it can be skipped. The lower search pins all except six switches, and the upper search drops the nuisance switch at 95 because none of its allowed queries can touch that site. The other nuisance site 46 is kept in both.

~~~js
function readTree({cross,spare,min=5,max=9,cert=false}){
const J=[44,46,48,50,...(spare?[95]:[]),98],n=J.length,N=2**n,A=Array.from({length:N},(_,i)=>i),mask=(1n<<BigInt(N))-1n;
const bit=(x,i)=>x>>J.indexOf(i)&1, f=x=>[0,1,2,2,1,2,1,2][bit(x,44)+2*(1-bit(x,48))+4*(1-bit(x,50))]+4*bit(x,98);
const out=Array(7).fill(0n);A.forEach(i=>out[f(i)]|=1n<<BigInt(i));
const truth=f((1<<2)+(1<<3)+(1<<(n-1))), goalMask=out[truth],Q=[];
for(let i=0;i<n;i++)for(let j=i;j<n;j++){
 if(!cross&&J[j]>50&&i!==j)continue;
 // -1 is an answer inconsistent with every true count.
 const K=Array(j-i+3).fill(0n);
 for(let m of A){let x=0;for(let k=i;k<=j;k++)x+=m>>k&1;K[x+1]|=1n<<BigInt(m);}
 Q.push([J[i],J[j],K]);}
const cache=Array.from({length:max+1},()=>new Map()), bmask=1n<<BigInt(N), key=(a,b)=>a*bmask+b;
let work=0;const win=(a,b,d)=>{
 // a is still truthful-only; b requires the lie.
 const U=a|b;if(!U||out.some(o=>(U&~o)===0n))return true;
 if(cert&&((U&goalMask)===0n||(U&~goalMask)===0n))return true;
 if(d===0)return false;
 const k=key(a,b), c=cache[d];if(c.has(k))return c.get(k);work++;
 for(const [i,j,K] of Q){
  let good=true;
  const outcomes=K.map(M=>[a&M,(b&M)|(a&~M)]).filter(([x,y])=>x||y);
  if(outcomes.some(([x,y])=>x===a&&y===b))continue;
  for(const [x,y] of outcomes)if(!win(x,y,d-1)){good=false;break;}
  if(good){c.set(k,true);return true;}
 }c.set(k,false);return false;
};
for(let d=min;d<=max;d++){const ok=win(mask,0n,d);console.log({cross,spare,cert,d,ok,work});if(ok)return d;}
}
if(readTree({cross:true,spare:true,min:6,max:6})!==undefined)throw Error("six shouldn't recover");
if(readTree({cross:false,spare:false,min:7,max:7})!==7)throw Error("seven should recover");
if(readTree({cross:true,spare:true,min:5,max:5,cert:true})!==undefined)throw Error("five shouldn't certify");
if(readTree({cross:false,spare:false,min:6,max:6,cert:true})!==6)throw Error("six should certify");
~~~
