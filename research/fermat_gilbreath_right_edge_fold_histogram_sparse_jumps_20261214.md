# Weighted endpoint spectra: absolute folds grow the jump ledger linearly

Use [Kaczynski's disjoint last-reflection certificate](https://github.com/eliottcassidy2000/math/blob/21f16d3dc8c06905545e69910c4c7f5a3b7638bd/research/gilbreath_disjoint_last_reflection_certificate_20261214.md) for a single bad gap, the atlas's [staircase-address mark](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md), and [the residue interval solver](https://github.com/eliottcassidy2000/math/blob/6d5c1d40a50a4c69c0b51e33a1c2329271b33ebd/research/fermat_gilbreath_endpoint_chart_fiber_interval_and_all_precision_alias_20261214.md) for attainable heights. Here the output is stronger and different: **the full number of input launches producing every height**, optionally with weights and chart restrictions.

Normalize the even edge to integer half-units. Let f(j) count the input gaps that currently give height j; extend by zero on negative integers. A first project may give weight one to every input gap in a cap, or use input weights selecting prime endpoints or a prescribed congruence class. Fix step K≥1 and store the finite jump measure
\[
d(j)=f(j)-f(j-K).
\]
This is the signed step edge in K residue lanes. A uniform interval on a single K-lane starts with just two jumps irrespective of cap magnitude. At any stage the count of all launches with height at most T is
\[
\sum_{j\le T}d(j)\bigl(1+\lfloor (T-j)/K\rfloor\bigr).
\]
Subtract from total mass to price the bad launches; an exact bin is recovered by subtraction at adjacent T. For old wall 1, only half-heights 0 and 1 give a final height 1, so use T=1.

## The fold recurrence

For g obtained by x↦|x−a|, one has g(0)=f(a), and g(k)=f(a+k)+f(a-k) for k>0. On the k≥K range of the jump table, **old jumps are routed once**:
- old position j≥a+K goes to j−a, with the same sign;
- old j≤a goes to a+K−j, with flipped sign;
- other old jumps do not feed this range.

Add f(a) at output address K to correct the fact that x=a has only one preimage. Finally, enter g(0),…,g(K−1) as the first K jump values (their previous values at spacing K were zero). This follows by subtracting the two expressions for g at distance K. Collisions of jump addresses are summed. Thus at most K+1 additional jump positions are needed per fold.

A chart constraint can instead force one side: clip its input to the appropriate half-line and apply a translation or reflection. The clip adds at most K jumps at its boundary; a unit-step affine map just transports or reverses the jump measure. When both signs are permitted modulo an even H, the normalized output is either an integer-centered fold or a half-integer-centered fold. The half-centered one is x↦max(x−a,a−x−1), with g(k)=f(a+k)+f(a−1−k) even at k=0. Thus old j≥a+K routes as before and old j≤a−1 routes to a+K−1−j with flipped sign. The first K values are entered as before, with no special tie repair. These rules apply on each normalized chart level, so finer locks K and the prescribed lower chart can coexist. This prices multiplicities, not just the number of connected pieces of the output support.

With J₀ initial jumps, there are at most J₀+m(K+1) after m folds, independent of the number of allowed launches. Each update takes O(J+K) dictionary/arithmetic operations at current size J: to obtain the O(K) boundary values, gather prefix mass per residue below the short boundary window and sweep the at most 2K+1 consecutive addresses of that window. No claim is made that this discovers the prime weights without a primality/sieve pass.

## Sharpness once K=1

The bound 2m+2 is attained from a whole unweighted interval. In integer half-units choose a_i=4·2^i, i=0,…,m−1, and initial [0,1+Σa_i]. At each stage there is one right-cap jump of weight −1; after subtracting the current driver it is at 2+Σ of future drivers. Every other incoming jump is at an address ≤a_(i−1)+1 for i>0 (at i=0 only the origin), so it reflects injectively to the band from a_i−a_(i−1) through a_i+1. This band avoids both boundary jumps 0,1 and the cap: in nonterminal steps the cap exceeds a_i+1, and in the final step it is 2 while the lower edge of the reflected band is at least 4. The incoming mass f(a_i) is 1 because all non-cap jumps sum to +1 and the cap lies farther right. Hence both new jumps are nonzero and no jumps cancel. The linear bound is sharp regardless of the exponential span of this example.

## A prime-labelled endpoint example; scope

At the true prefix through 43 (depth 13), take all positive even trial gaps through 14 (the even log² cap). Five launches give height 1; one gives height 3; one gives height 5. Weighting a launch by whether the endpoint is prime retains just two launches, both height 1; the two bad outcomes correspond to composite 55 and 57. This is the exception isolated by [Littlewood's finite radius scan](https://github.com/eliottcassidy2000/math/blob/57cdd40581a820e4640c7ac2c1f39e640397af77/research/gilbreath_bounded_last_gap_residue_intervals_and_cramer_scale_scan_20261214.md), not an all-depth claim. For other true prefixes, this ledger can turn a trial cap and chart into an exact failure histogram. It cannot prove a cap for the immediate prime, or a bound on how many primes enter a failure bin.

## Replay

128,000 random integer and half-integer fold steps compared to direct weighted enumeration on the input rail; sharp family through m=30; prime endpoint example replayed by trial division.

```js

function step(D,a,K,half=false){
 const Q=new Map();const add=(j,v)=>{if(v)Q.set(j,(Q.get(j)||0)+v);};
 for(const [j,v] of D){
   if(j>=a+K)add(j-a,v);
   if(j<=a-(half?1:0))add(a+K-j-(half?1:0),-v);
 }
 const f=z=>{let v=0;for(const [j,d] of D)if(j<=z&&(z-j)%K===0)v+=d;return v;};
 for(let j=0;j<K;j++)add(j,f(a+j)+((j||half)?f(a-j-(half?1:0)):0));
 if(!half)add(K,f(a));
 return new Map([...Q].filter(x=>x[1]));
}
function diff(f,K){
 const d=new Map();for(const [j,w] of f){d.set(j,(d.get(j)||0)+w);d.set(j+K,(d.get(j+K)||0)-w);}
 return new Map([...d].filter(x=>x[1]));
}
let checks=0,seed=19213;function rnd(k){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%k;}
for(let z=0;z<16000;z++){
 const K=1+rnd(7),lo=rnd(12),hi=lo+K*rnd(15);let f=new Map();
 for(let j=lo;j<=hi;j+=K)f.set(j,1);
 let d=diff(f,K);
 for(let y=0;y<8;y++){
  const a=rnd(75)-10,half=!!rnd(2),g=new Map();
  for(const [j,w] of f){const h=half?Math.max(j-a,a-j-1):Math.abs(j-a);g.set(h,(g.get(h)||0)+w);}
  const want=diff(g,K),e=step(d,a,K,half);
  if(e.size!==want.size||[...want].some(([i,v])=>e.get(i)!==v)||e.size>d.size+K+1)throw Error("histogram");
  d=e;f=g;checks++;
 }
}
for(let m=1;m<=30;m++){
 const A=Array.from({length:m},(_,i)=>4*2**i),U=1+A.reduce((x,y)=>x+y,0);
 let d=new Map([[0,1],[U+1,-1]]);
 for(const a of A)d=step(d,a,1);
 if(d.size!==2*m+2)throw Error("sharp jumps");
}
function prime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
const p=Array.from({length:50},(_,i)=>i).filter(prime).slice(0,14);
let top=p.slice(1).map((q,i)=>q-p[i]),A=[];
while(top.length){A.push(top.at(-1));top=top.slice(1).map((v,i)=>Math.abs(v-top[i]));}
const w=A.pop();if(w!==1||p.at(-1)!==43)throw Error("prime fixture");
for(const onlyPrime of [false,true]){
 const f=new Map();for(let x=1;x<=7;x++) if(!onlyPrime||prime(43+2*x))f.set(x,1);
 let d=diff(f,1);for(const a of A)d=step(d,a/2,1);
 let r=new Map(),v=0;for(let x=0;x<=7;x++){v+=d.get(x)||0;const h=Math.abs(2*x-1);if(v)r.set(h,(r.get(h)||0)+v);}
 const want=onlyPrime?"1:2":"1:5,3:1,5:1";
 if([...r].map(x=>x.join(":")).join(",")!==want)throw Error("fixture histogram");
}
console.log(checks,"weighted fold checks; sharp family and prime fixture pass");

```
