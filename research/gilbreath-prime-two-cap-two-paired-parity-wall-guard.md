# One cap-two pulse ledger decodes both adjacent Gilbreath traces

**PROVED for the cap-two scalar interface; not a prime-2 proof.** Let b_t be the second half-gap trace, a_t the first half-gap trace, and w_t the original odd wall at the same row, with updates
```
a_(t+1)=|a_t−b_t|,       w_(t+1)=|w_t−2a_t|.
```
Extend the [alternating-pulse gate](https://github.com/eliottcassidy2000/abstract-structures/blob/bdb39f2722dbb1cbb2bb169cc5d3401c3d38d700/abstract-concepts/gilbreath-cap-two-alternating-pulse-interval-gate.md) from the adjacent half-gap trace to exact first-crossing and hot-duration certificates for the original wall. Assume b_t∈{0,1,2} in the monitored segment and that the incoming cap a_t≤2 and w_t≤3 already holds. Those caps are eventually automatic if the b cap is eventual and b=1 recurs: infinite such updates cool a, and then a=1 recurs and cools w. An update while w>3 cannot raise it.

## Two parity lanes, not just total pulse parity

Take a complete even phase T,...,S, where b_(T−1)=b_S=1, a_(T−1)=1 and a_T=0. Then w_T=w_(T+1)=1. All b_t for T≤t<S are 0 or 2, and the wall output of this phase is at times T+2,...,S+1. At time S+2 the following odd phase resets the wall. Put p_t=b_t/2 for T≤t<S, x_t=a_t/2 on the even phase, and y_t=(w_t−1)/2. Up to the last update out of the even phase, the exact binary equations are
```
x_(t+1)=x_t XOR p_t,       y_(t+1)=y_t XOR x_t,
y_(t+2)=y_t XOR p_t       (T≤t<S).
```
Indeed a=0 keeps w, a=2 swaps 1 and 3, and a=1 resets it to 1. Eliminate x to get the last identity, which shares one pulse ledger across the two adjacent wall computations. Equivalently x at a time is the total prefix pulse parity, whereas y at that time is the prefix pulse parity restricted to the **same time parity**. The first pulse at t therefore makes the first hot a at t+1 and the first hot w at t+2. Odd phases admit any number of b=2 updates, since a=1 throughout and w is reset.

For each parity, sort pulse times u₁<u₂<... in that lane. A completed pair u_(2j−1),u_(2j) gives wall heat exactly at u_(2j−1)+2,u_(2j−1)+4,...,u_(2j), a total of (u_(2j)−u_(2j−1))/2 cells. An unpaired final pulse contributes on its parity from its own +2 through S+1. This gives the exact count and locations without listing the zeros. Every k pulses in an even phase force at least ceil(k/2) hot wall cells and this bound is sharp as the phase length varies: space paired pulses two time steps apart on one lane, and put any unpaired pulse last.

The final two wall cells report only the two pulse parities. They can both be 1 although there was a hot excursion: [2,0,2] followed by the boundary 1 makes the single w=3 at T+2 but ends with two 1s. This is the shortest endpoint-invisible nonempty pulse tape, since one pulse changes one final parity, and two pulses must share a time parity. Conversely [2,2] followed by 1 returns x to zero before the boundary yet changes **both** endpoint wall parities. Hence a guard that sees only terminal a, or even just the total pulse parity, cannot replace the marked two-lane input.

## Finite exact checks and arithmetic gap

The replay below checks every ternary-even-phase input of length through 12 (binary pulse masks, even phase entered clean), and the genuine first 6,000 primes. In that prime check the whole trace shown by the replay has b in {0,1}; the 1,464 complete monitored even phases have maximum interior length 12, no b=2 pulses, and no hot wall output. This is a finite sanity check, not novelty in numerical verification or evidence for eventual cap two. The arithmetic missing step is still to exclude infinitely many pulses in the even phase on the actual anchored tape, and to justify a cap or another replacement for this finite interface. The endpoint-invisible witness is a forcing tape, not a consecutive-prime counterexample.

```js

function exactPrimeTrace(N){
 const bound=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+2)),sieve=new Uint8Array(bound+1);
 for(let i=2;i*i<=bound;i++)if(!sieve[i])for(let j=i*i;j<=bound;j+=i)sieve[j]=1;
 const primes=[];for(let i=2;i<=bound&&primes.length<N;i++)if(!sieve[i])primes.push(i);
 let r=primes,a=[],b=[],w=[];for(let k=0;r.length>=3;k++){
  w.push(r[0]);a.push(r[1]/2);b.push(r[2]/2);r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));
 } // row 0 is the prime row, not the half-gap row
 return {w:w.slice(1),a:a.slice(1),b:b.slice(1)};
}
function scan(v){
 const {a,b,w}=v;let admitted=0,pulses=0,longest=0,oddPulses=0,oddBrackets=0,obs=null;
 for(let t=1;t+2<a.length;t++){
  if(b[t-1]!==1||a[t-1]!==1||a[t]!==0||w[t]!==1)continue;
  let u=t;for(;u+2<a.length&&b[u]!==1&&b[u]<=2;u++);
  if(u+2>=a.length||b[u]!==1)continue;
  admitted++;longest=Math.max(longest,u-t);let x=[0,0];
  for(let j=t;j<u;j++){if(b[j]===2){pulses++;x[j&1]^=1;}if(w[j+2]!==1+2*x[j&1])throw [t,j];}
 }
 for(let t=1;t+2<a.length;t++){
  if(b[t-1]!==1||a[t-1]>2||a[t]!==1)continue;
  let u=t;for(;u+2<a.length&&b[u]!==1&&b[u]<=2;u++);
  if(u+2>=a.length||b[u]!==1)continue;
  oddBrackets++;for(let j=t;j<u;j++)if(b[j]===2){oddPulses++;obs??=[t,j,u];}
 }
 return [admitted,pulses,longest,oddBrackets,oddPulses,obs];
}

for(let n=0;n<=12;n++)for(let m=0;m<(1<<n);m++){
 let a=0,w=1,Y=[1],state=[0,0],first=-1,pulse=0;
 for(let i=0;i<=n;i++){
  w=Math.abs(w-2*a);Y.push(w);
  const p=i<n ? (m>>i)&1 : 0;
  if(p){a=Math.abs(a-2);pulse++;if(first<0)first=i;}
 }
 for(let i=0;i<n;i++){
  state[i&1]^=(m>>i)&1;if(Y[i+2]!==1+2*state[i&1])throw Error("lane");
 }
 if((first<0?-1:first+2)!==Y.indexOf(3))throw Error("first");
 if(Y.filter(x=>x===3).length<Math.ceil(pulse/2))throw Error("budget");
}
console.log(scan(exactPrimeTrace(6000)));
```
