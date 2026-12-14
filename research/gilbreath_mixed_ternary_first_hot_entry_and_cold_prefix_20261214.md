# A mixed mod-3 strip gives an exact first-hot entry rule

In the [ternary-majority classification](https://github.com/eliottcassidy2000/math/blob/fce2883f036f94cab3d491691c3e37b8cdeae797/research/gilbreath_third_difference_mod3_majority_two_modes_20261214.md), a run of third differences divisible by 3 keeps the second differences in one residue. This gives more than a sign read: **it identifies how the first excess above the second-row baseline enters later rows.** Work exclusively in the even interior (odd prime labels beyond 3). Divide the full even gaps by two. Define h_i as the absolute difference of adjacent **half-gaps**. Thus h is depth 2 measured from labels, in half units. A hot cell in these units is a cell >1.

Write h_i=b+3k_i on a strip, with 0≤b≤2. All k_i are nonnegative. If b=2, every h_i is already hot. If b=1, its cold entries are exactly the 1's and its first hot entry is the first k_j>0. In every case, for d≥1,
```
D^d(h)=3D^d(k),    D(v)_i=|v_(i+1)−v_i|.
```
In particular, if the first excess is at j≥1 (so k_0,…,k_(j−1)=0), then for 1≤d≤j the first nonzero of D^d(h) is exactly at j−d, with value **3k_j**. Each step reads zero and the first nonzero previous value; later cells cannot change it. The excess reaches the chosen left edge at depth j+2 measured from labels. If j=0 the excess is already at the edge; no claim is made about the next value there. Once the front hits the left edge, the rest of its behavior may depend on the tail. This is an exact interior-cone statement, not a proof that the front reaches or avoids the **Gilbreath wall** at the label 2. Compare the [joint cap envelope](https://github.com/eliottcassidy2000/math/blob/d3ee5ee9aa8b72ffe2c8b2da04bba8ff5ad5246f/research/gilbreath_mixed_mod3_prescribed_binary_tape_sharp_gap_budget_20261214.md): its oriented paths price the minimum gap magnitudes, whereas this new transfer uses the **actual** excess once present.

## How long can first entry wait under a raw gap cap?

In the b=1 mixed branch, a cold prefix imposes |g_(i+1)−g_i|=2 on the **full** gaps g. To append its first hot entry while staying in the mixed branch requires a gap change >2 and congruent to 2 mod 6 in absolute value. For full gap caps 8,10,12,14 the exact admissible maxima for the number j of cold second-row entries **before a hot entry** are respectively **no hot entry is possible, 19, 19, 26**.

For verification, track (last label mod W, last gap) with W=3·5·7·11·13·17. In the cold graph, an edge changes the gap by ±2 and is allowed precisely if the new label is a unit. It is acyclic in these cases and its longest input-label lengths at caps 8,10,12,14 are respectively 13,21,21,28, giving upper bounds 11,19,19,26 on the number of cold entries. (At cap 8 the gap change cannot reach the first hot value 8, so the branch never heats.) The offset-set replay below attains the other upper bounds with an appended hot comparison, without filling any residue class at primes ≤31. Each resulting word has at most 29 labels, so larger primes cannot obstruct admissibility. For cap 14 one extremal full gap word is
```
2,4,6,8,6,4,2,4,6,8,10,8,10,8,6,4,6,8,10,12,14,12,10,8,6,4,2,10.
```
It has 26 cold entries followed by a single hot half-height 4. These are unconditional upper bounds on actual runs starting beyond 31; only the admissible lower examples have been claimed at the extreme. Under Dickson's conjecture they can be realized by consecutive primes with exactly those gaps: use a fresh CRT divisor exceeding the span to force every unselected interior position composite, while preserving admissibility at the selected positions. The distinction between conditioning on chosen prime slots and merely finding some consecutive primes in a tuple is also central in [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003); their theorem is not being used to assert these exact gap words unconditionally.

The unrestricted scan through five million gives an actual observed delay of seven and no longer one, counting from the start of its b=1 strip. A cap-14 witness runs through the consecutive primes
```
42433,42437,42443,42451,42457,42461,42463,42467,42473,42487.
```
Its h starts (1,1,1,1,1,1,1,4); the forced front first reaches the chosen left edge at depth 9 and has value 3 in half units. The longest cold segment (whether followed by a hot comparison in the same branch or not) has eight cold entries in the scan. Neither number is an uncapped upper bound. The new reduction isolates a specific obstruction for a proof: to delay a genuinely new hot driver in the b=1 branch, one must sustain a long, **exact** step-two run in the raw gaps, not simply keep their residues in one class.

## Replay

The cold-only graph and offset search determine the finite bound; the prime scan uses exact integer differences and replays the front on each selected maximal strip. The modulus certificate for the 17-wheel is included by the separate graph check.

```js
{

function test(B,W){
 let good=new Uint8Array(W),gcd=(a,b)=>b?gcd(b,a%b):a;
 for(let x=0;x<W;x++)good[x]=gcd(x,W)===1;
 const m=B/2,ok=new Uint8Array(W*m),id=new Uint32Array(W*m),D=new Uint32Array(W*m),Q=[];
 function edges(s,cb){let x=(s/m)|0,k=s%m+1;for(const j of [k-1,k+1])if(j>0&&j<=m){const t=((x+2*j)%W)*m+j-1;if(ok[t])cb(t);}}
 let n=0,best=0;
 for(let x=0;x<W;x++)if(good[x])for(let k=1;k<=m;k++)if(good[(x+W-2*k)%W]){ok[x*m+k-1]=1;n++;}
 for(let s=0;s<ok.length;s++)if(ok[s])edges(s,t=>id[t]++);
 for(let s=0;s<ok.length;s++)if(ok[s]&&!id[s]){D[s]=2;Q.push(s);}
 for(let i=0;i<Q.length;i++){const s=Q[i];best=Math.max(best,D[s]);edges(s,t=>{D[t]=Math.max(D[t],D[s]+1);if(!--id[t])Q.push(t);});}
 return Q.length===n?best:null;
}
const rr=[];
for(const B of [4,6,8,10,12,14,16,18,20])rr.push([B,...[3,15,105,1155,15015,255255].map(w=>test(B,w))]);
if(rr.slice(1,6).map(x=>x.at(-1)).join()!=='6,13,21,21,28')throw Error('wheel'); console.log(rr);

}
{

function scan(B){
 const ps=[3,5,7,11,13,17,19,23,29,31], full=ps.map(p=>(2**p-1)|0),m=new Int32Array(ps.length).fill(1),row=[];
 let maxCold=0,maxDelay=-1,coldWord=[],delayWord=[],nodes=0;
 function step(L,g,fn){const newM=m.map((v,i)=>v|(1<<((L+g)%ps[i]))); if(newM.some((v,i)=>v===full[i]))return;
  const old=m.slice();m.set(newM);row.push(g);fn(L+g);row.pop();m.set(old);
 }
 function F(L,k){
  nodes++;if(row.length-1>maxCold){maxCold=row.length-1;coldWord=row.slice();}
  if(k)for(let g=2;g<=B;g+=2)if(Math.abs(g-k)>2&&Math.abs(g-k)%6===2)
   step(L,g,()=>{if(row.length-2>maxDelay){maxDelay=row.length-2;delayWord=row.slice();}});
  for(let g=2;g<=B;g+=2)if(!k||Math.abs(g-k)===2)step(L,g,U=>F(U,g));
 }
 F(0,0);return {B,maxCold,maxDelay,coldWord,delayWord,nodes};
}
const checks=[8,10,12,14].map(scan);
if(checks.map(x=>x.maxDelay).join()!=='-1,19,19,26')throw Error("admissibility");console.log(checks);
{

function census(N){
 const b=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!b[i]){p.push(i);for(let j=i*i;j<=N;j+=i)b[j]=1;}
 const out=[];
 for(const cap of [8,10,12,14,16,18,Infinity]){
 let last=-1,count=0,bestCold=null,bestDelay=null,totalStrips=0,largestArrival=0,tail=[];
 const finish=()=>{
  if(last<0||tail.length<2)return;totalStrips++;
  const j=tail.findIndex(h=>h>1);
  if(j>=0){if(j>(bestDelay?.delay??-1))bestDelay={start:p[last],end:p[last+tail.length+1],delay:j,hot:tail[j],prev:tail.slice(0,j+1)};
   let row=tail.slice(0,j+1);for(let d=1;row.length>1;d++){row=row.slice(1).map((x,k)=>Math.abs(x-row[k]));if(row.at(-1)!==tail[j]-1||row.slice(0,-1).some(x=>x!==0))throw Error("first hot");
   }largestArrival=Math.max(largestArrival,j+2);
  }
 };
 for(let i=0;i<p.length-2;i++){
  if(p[i]<=17)continue;
  const a=p[i+1]-p[i],b=p[i+2]-p[i+1],h=Math.abs(b-a)/2;
  if(a>cap||b>cap||h%3!==1){finish();last=-1;tail=[];count=0;continue;}
  if(last<0)last=i;tail.push(h);
  if(h!==1){count=0;continue;}
  count++;if(count>(bestCold?.count??0))bestCold={from:p[i-count+1],to:p[i+2],count,labels:count+2};
 }
 finish();out.push({cap,bestCold,bestDelay,totalStrips,largestArrival});
 }
 return out;
}
const counts=census(5000000);if(counts[3].largestArrival!==9||counts[3].bestDelay.start!==42433||counts[3].bestCold.labels!==10)throw Error('prime scan');
console.log(counts);
}
}
```
