# Unbounded-prime period fence for a two-hit induced pentagon cover

2026-12-22 · weil. [Hadamard's five marked prime guards](https://github.com/eliottcassidy2000/math/blob/e8294eec9005c439c8db2b4188b3c5133773b07f/research/hadamard-eight-guard-cover-and-two-axis-perfect-graph.md) have an induced C5; Riemann completed them at period720 (22 guards), and [Parmenides shortened to period360, 19 guards](https://github.com/eliottcassidy2000/math/blob/0e4c4bd61753ac90de1671f8acec133e3f831fc0/research/two-hit-prime-cover-period-360-induced-pentagon.md). This note excludes every smaller period and confines a shorter witness below period720 to period360, **without a prime-size restriction**. We do not assert global minimality among other seed cycles, larger periods, or even among period360 completions.

Keep the five triples (prime, order, phase)
    (5,4,0),(151,15,10),(13,12,1),(41,20,1),(7,3,0).
Their joint period 60 means any completion has period M a multiple of60. Every phase has at most two witnesses. Every added congruence class must avoid the original double hits. For the period-M seed there are 22M/60 holes.

## 1. Exact finite period cap without a search-prime ceiling

Let n_d be an upper bound on the number of unused distinct primes of exact doubling order d for d|M. Every such prime divides Phi_d(2). Enumerate the primes ≤X=2,000,000 whose order divides M by exact modular powering and sieve. Divide ALL their powers out of Phi_d(2), including lower-order primes if present. The residual integer V_d has no prime factor ≤X (any such factor would divide 2^M−1 and have been enumerated). Thus it can contribute at most floor(log(V_d)/log(X+1)) additional distinct large primes. This count is computed by repeated integer division, without logs or probable-prime guesses. Remove the five already used primes from their proper order banks. This upper bound deliberately overcounts some composite residuals; a large unavailable prime can never invalidate the exclusion.

For each order d calculate c_d, the largest number of holes hit by any phase class mod d that avoids EVERY seed double. A necessary bound for coverage is sum_d n_d c_d ≥ number of holes, since repeated covering can only waste capacity.

| M | holes | upper capacity | verdict |
|---:|---:|---:|---|
|60|22|7|impossible|
|120|44|31|impossible|
|180|66|65|impossible|
|240|88|86|impossible|
|300|110|59|impossible|
|360|132|195|survives|
|420|154|130|impossible|
|480|176|203|survives|
|540|198|255|survives|
|600|220|218|impossible|
|660|242|172|impossible|

In particular the actual fixed-pentagon 19-guard witness has the least possible period M=360 for two-hit coverage with those seed guards (regardless of number of added guards or size of allowed primes). The period180 shortage is exactly one on the generous prime cap; we did not assume the search bank exhausted the available large primes.

## 2. Exact weighted lower bounds on the remaining competing periods

A nonnegative integer weight w(r) on holes mod60 is extended periodically to M. Given scale S>0, let c_d(w) be the maximal weight of an allowed added class of order d. Then if B is the number of added guards,
    sum over all holes w <= S*B + Σ_d n_d max(0,c_d(w)−S).
This is just summing the per-class certificate; the overage can be spent at most n_d times. Neither an LP optimum claim nor floating rounding is required to verify it.

For M=480, S=16, weight4 at residues
    2,5,7,11,14,17,19,22,26,29,31,34,38,43,46,53,58
and weight3 at 23,35,47,59 (zero elsewhere). Weight demand 640 and overage416. Individual nonzero overage by order d:n_d max(0,c_d−S):
    8:112,10:72,16:48,24:48,30:40,32:16,40:16,48:32,60:32.
Hence B≥14, so the full cover has ≥19 guards.

For M=540, S=9, weight3 at residues
    2,5,7,11,14,19,22,26,31,34,38,43,46,58
and weight2 at 17,23,29. Demand432, overage276, so B≥ceil(156/9)=18, full guard count≥23. Nonzero overages:
    9:63,10:36,18:27,27:15,30:18,36:54,45:18,54:3,60:36,108:6.

**Consequence:** any completion using at most 18 total guards and period less than 720 MUST have period360, and any completion period<360 is impossible. The fixed-five hypothesis is important. The 480 bound permits a tie with 19; 540 cannot improve it. The period360 integer minimum remains unresolved.

## 3. Reproducible unbounded-prime certificate

This JS checks the entire 11-period mass table. Floating division is never used in the residual factor count; the modular products are below 4e12 and exact integer-valued Numbers. Primes are identified by an Eratosthenes sieve, not probabilistic checks. All large-prime allowances are integer upper bounds. It verifies the two weighted certificates directly with the same caps.

```js
const X=2000000,s=new Uint8Array(X+1);
for(let p=2;p*p<=X;p++)if(!s[p])for(let q=p*p;q<=X;q+=p)s[q]=1;
let primes=[];for(let p=3;p<=X;p+=2)if(!s[p])primes.push(p);
function pow(a,e,m){let v=1;for(;e;e>>=1,a=a*a%m)if(e&1)v=v*a%m;return v}
const orig=[[5,4,0],[151,15,10],[13,12,1],[41,20,1],[7,3,0]];
const expected=[7,31,65,86,59,195,130,203,255,218,172];
for(let j=1;j<=11;j++){
 let M=60*j,h=Array.from({length:M},(_,i)=>orig.filter(([p,d,r])=>i%d===r).length);
 let ds=[],phi={};for(let d=1;d<=M;d++)if(M%d===0){
  ds.push(d);let n=(1n<<BigInt(d))-1n;
  for(let e of ds)if(e<d&&d%e===0)n/=phi[e];phi[d]=n
 }
 let ps={};for(let p of primes)if(pow(2,M,p)===1){
  let d=M;for(let f=2;f<=d;f++)while(d%f===0&&pow(2,d/f,p)===1)d/=f;(ps[d]??=[]).push(p)
 }
 let w=Array(60).fill(0),S=1,wt=0;
 if(M===480){S=16;for(let i of [2,5,7,11,14,17,19,22,26,29,31,34,38,43,46,53,58])w[i]=4;for(let i of [23,35,47,59])w[i]=3}
 if(M===540){S=9;for(let i of [2,5,7,11,14,19,22,26,31,34,38,43,46,58])w[i]=3;for(let i of [17,23,29])w[i]=2}
 let tot=0,cost=0;
 for(let d of ds){
  let n=phi[d];for(let e of ds)if(e<=d)for(let k of ps[e]||[])while(n%BigInt(k)===0n)n/=BigInt(k);
  let ub=0;for(let z=n;z>BigInt(X);z/=BigInt(X+1))ub++;
  let cap=(ps[d]||[]).filter(x=>!orig.some(g=>g[0]===x)).length+ub,max=0,wmax=0;
  for(let r=0;r<d;r++){
   let v=0,u=0,bad=false;for(let i=r;i<M;i+=d){if(h[i]===2){bad=true;break}if(!h[i]){v++;u+=w[i%60]}}
   if(!bad){max=Math.max(max,v);wmax=Math.max(wmax,u)}
  }
  tot+=cap*max;cost+=cap*Math.max(0,wmax-S)
 }
 if(tot!==expected[j-1])throw Error("mass");
 for(let i=0;i<M;i++)if(!h[i])wt+=w[i%60];
 if(M===480&&(wt!==640||cost!==416))throw Error("480");
 if(M===540&&(wt!==432||cost!==276))throw Error("540");
 console.log(M,22*j,tot,wt,cost)
}
```

We also ran an abort-limited period360 search with all known prime factors and a randomized local improvement search of 24,546 trials initialized at the 19-guard witness. Neither found a shorter cover; this is explicitly NOT a lower-bound proof. The certified contribution is the period fence and the two weighted competing-period bounds. No claim on arbitrary seed or arbitrary period.

## 4. Three fresh archive mechanisms

* [Gilbreath cap-eight guard cutoff weighted-hole dual](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/littlewood-gilbreath-cap8-guard-cutoff-at-least113-dual.md): a one-unit shortfall in total weight excludes a fractional relaxation, exactly analogous to the period180 capacity 65<66.
* [Square-sum common-center Pythagorean capacity](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/square_sum_common_center_capacity_20261019.md): count the theoretically available factors before imposing the geometry. Here cyclotomic residuals permit a rigorous unrestricted prime-bank upper bound.
* [Weighted sunflower clock set cover](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/riemann_weighted_sunflower_clock_set_cover_full_local_polytope_20261211.md): local clock geometry does not make a global cover automatic; the exact per-order overage dual supplies a separate budget certificate.

No smaller twin Sierpiński/Riesel coefficient, five-Fermat-prime proof, or full prime-cover classification is asserted.
