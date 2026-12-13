# Optimal marked-probe latency for recovering arbitrary Rule 90 seeds

The [partial-reflection graph](https://github.com/eliottcassidy2000/math/commit/3ef74465e505fb792aea60e3d77344a882735478) solves a prescribed window, including the two-adjacent-probe optimum. The [one-cell recurrence atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/1d9298df48e44096fd0d0b8498ba38f4af946e5d/abstract-concepts/one-cell-circulant-recurrence-and-rule90-readout.md) instead asks which time words can be emitted. Here the probes are chosen once and recover the *entire arbitrary seed*. They read known times 0,...,L−1; no promised cover family, periodicity, noise, or unknown time is assumed.

**Unshifted theorem.** For n≥2 and 2≤k≤n, the smallest number L of consecutive rounds for recovery with at most k fixed probes is ceil(n/k). There is a schedule with exactly n individual observations meeting that horizon.

The lower bound is kL≥n. For the upper bound take L=ceil(n/k) and first use probes 0 and 1. Their reads give initial bits on [1−L,L], interpreting the indices mod n. Indeed at time t>0 the leading pairs are −t,t and 1−t,1+t; each inner endpoint is already known, and the lower-degree terms are eliminated by previous reads at that site. If the first 2L planned observations would exceed n, stop as soon as n consecutive labels are known, dropping the last redundant read on an odd-sized ring. Otherwise put the next probe at L+1, directly to the right of the recovered interval. Its time-zero bit is new, and for every t=1,...,L−1 the endpoint L+1−t is already inside the known interval, so the pair read gives the new site L+1+t. This appends exactly L consecutive labels. Repeat with probes at 2L+1,3L+1,..., truncating the last block when n sites are known. There are no repeated vertices among the first n consecutive labels and no need to wrap the argument through a repeated mark. Thus the first n observations are all independent, and at most ceil(n/L)≤k probes are used (with two at the initial step). The lone-probe obstruction for n≥3 is reflection symmetry.

**Shifted theorem.** For the one-cell shifted rule I+S², on *odd* n the same ceil(n/k) bound holds even for k=1. On *even* n with 2≤k≤n the exact minimum is
```
L = ceil((n/2)/floor(k/2)).
```
Again no more than n individual reads are needed. Time t at p has one leading term at p+2t after eliminating lower shifts via earlier reads. Thus a probe sees a consecutive block of length L along its +2 rail. If there is one rail (odd n), tile that cyclic order by such blocks. For even n, each of the two independent rails has n/2 variables. With k probes one rail receives at most floor(k/2), which gives the lower bound; tiling each rail gives equality. The sign of the spatial shift is immaterial if the probe placement is reflected.

At n=105 the independently chosen sites 0,3,10 are eventually observable but first recover at time 47; probes 0,1,36 attain the optimal time 34 with three probes. For even n=106 with three probes, the last read is at time 35 unshifted but at time 52 shifted. Thus eventual identifiability, sharp latency, and the ability to synthesize one output word are genuinely different, even before the arithmetic cover marks are imposed.

## Exact replay (Node)

The certificate independently builds the actual Rule 90 rows and checks binary rank and timing for 8,054 cases.
```js
function plan(n,k){
 if(n===1)return [[0,0]];
 const L=Math.ceil(n/k),Q=[];
 function push(p,t){Q.push([p,t]);}
 push(0,0);push(1,0);
 for(let t=1;t<L&&Q.length<n;t++){push(0,t);if(Q.length<n)push(1,t);}
 for(let p=L+1;Q.length<n;p+=L)for(let t=0;t<L&&Q.length<n;t++)push(p,t);
 return Q.map(([p,t])=>[p%n,t]);
}
function rank(n,Q,shifted=false){const N=BigInt(n),H=(1n<<N)-1n, u=x=>shifted? x^(((x<<2n)&H)|(x>>(N-2n))) : (((x<<1n)&H)|(x>>(N-1n)))^((x>>1n)|((x&1n)<<(N-1n)));
 const B=Array(n).fill(0n);
 for(const [p,t] of Q){let w=1n<<BigInt(p);for(let j=0;j<t;j++)w=u(w);
  while(w){const h=w.toString(2).length-1;if(!B[h]){B[h]=w;break;}w^=B[h];}}
 return B.filter(Boolean).length;
}
function reach(n,P){for(let T=0;T<n;T++)if(rank(n,P.flatMap(p=>Array.from({length:T+1},(_,j)=>[p,j])))===n)return T;return -1;}
let checks=0;
for(let n=2;n<=90;n++)for(let k=2;k<=n;k++){const Q=plan(n,k),L=Math.ceil(n/k);
 if(Q.length!==n||new Set(Q.map(x=>x[0])).size>k||Math.max(...Q.map(x=>x[1]))!==L-1||rank(n,Q)!==n)throw Error([n,k]);checks++;}
if(checks!==4005)throw Error(checks);
function shiftPlan(n,k){
 const rail=n%2?1:2,h=n/rail,L=Math.ceil(h/Math.floor(k/rail)),Q=[];
 for(let a=0;a<rail;a++)for(let j=0;j<h;j+=L)for(let t=0;t<Math.min(L,h-j);t++)Q.push([(a+2*j)%n,t]);
 return {Q,L};
}
let schecks=0;
for(let n=2;n<=90;n++)for(let k=(n%2?1:2);k<=n;k++){
 const {Q,L}=shiftPlan(n,k);
 if(Q.length!==n||new Set(Q.map(x=>x[0])).size>k||Math.max(...Q.map(x=>x[1]))!==L-1||rank(n,Q,true)!==n)throw Error([n,k]);schecks++;
}
if(schecks!==4049)throw Error(schecks);
if(reach(105,[0,3,10])!==47||reach(105,[0,1,36])!==34)throw Error('105');
console.log(checks,schecks);
```
