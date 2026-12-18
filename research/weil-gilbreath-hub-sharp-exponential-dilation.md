# Sharp exponential dilation for the cap-291 Gilbreath hub

Let D_m be the least positive integer scalar for which a concatenation of m hub returns, with every endpoint offset multiplied by D_m, is an admissible prime tuple. The return shape is the fixed (15,162) cap-291 hub with 180 gaps and advance 60,060 per return; the 108 words are freely selectable per return. Admissible means that for every prime the endpoint offsets omit at least one residue. This definition does not assume the existence of an actual run.

**The asymptotic rate is exact: log D_m = (29.33976973604… + o(1))m.** More precisely, let F_m be the product of primes above 13 which are individually impermissive at depth m before dilation. Then
```
0 <= log D_m - log F_m = O((log m)^2).
```
The individually forced primes account for all the linear cost, even though the [depth-selected joint bank](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md) has genuine extra obstructions at finite depths.

## 1. The compulsory prime product

Write M=10010 and divide the offsets by 6 in calculations modulo p>13. The [mandatory clock](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md) has 144 mandatory offsets O in [0,M], including 0 and M, and 77 other offsets in the union of the words. For a=p^{-1} mod M define d(a) as the largest gap in the sorted list of aO mod M, with the endpoint M lifted to M. Since the integer positions of the bad hub starts in macro-index order are (k_o p-o)/M, k_o=ao mod M with k_M=M, the largest circular gap G_p of bad start positions is
```
G_p = (d(a)/M)p + O(1)
```
with a uniform additive error (the circular gap from p-1 back to 0 is 1). A prime p>M is individually permissive iff G_p>m: at a start which avoids all mandatory endpoints for m returns, each return can meet at most one optional endpoint, because all its offsets lie in an interval of length M<p. There is a word avoiding that optional endpoint. Thus in the residue class p^{-1}=a, the individually impermissive primes are exactly the primes up to (M/d(a))m, with at most O(1) differences at the endpoint. The exceptional fixed primes up to M contribute O(1) to the logarithm. The prime number theorem for fixed arithmetic progressions (e.g. [explicit estimates of Bennett, Martin, O'Bryant and Rechnitzer](https://personal.math.ubc.ca/~andrewr/pubs/EBPAP.pdf)) gives
```
log F_m = (kappa+o(1))m,
kappa = (1/2880) sum_{gcd(a,10010)=1} 10010/d(a).
```
The residue class average, not the maximum or the minimum gap, gives this constant. All factors of F_m must divide every feasible dilation: multiplication by a unit cannot change an endpoint set covering a complete residue field.

## 2. Uniform synchronization costs only a thin strip of primes

Include in the dilation every prime in F_m, all primes between 13 and M (a fixed cost), and all remaining individually permissive primes with G_p-m < C log m, where C is a large fixed absolute constant. In each of the fixed residue classes there are O(log m) integers in this strip by the formula for G_p. They are of size O(m); their total logarithmic cost is O((log m)^2). Primes at most 13 already pass because the original hub was built on their wheel; multiplying by a unit preserves that, and a prime dividing the dilation passes automatically.

Choose the m return words independently and uniformly. Fix an unpaid nontrivial prime p (only primes at most 180m+1 can matter). There are at least G_p-m >= C log m start phases avoiding all mandatory endpoints: look inside the largest clean gap in macro-index order. Since permissiveness entails m<p, each of the 77 optional offsets can hit at most one return for a given phase. Each return sees at most one optional hit. The probability of a successful phase is at least delta=3^(-77), since every optional offset is absent from at least a third of the 108 words.

Two phases use a common random return word only if their difference is a difference of two optional offsets modulo p. Greedy selection from the mandatory-clean starts therefore gives at least (C log m)/(77^2+1) phases with disjoint random return sets. They succeed independently. The chance that the prime fails at all its phases is at most exp(-delta C log m/(77^2+1)). Choose C so this is <= m^(-3), and take a union bound over at most 180m+1 primes. The result is a **single** physical word passing every unpaid prime. There is no assumption of independence between primes. This proves the upper bound on log D_m and the stated rate.

## 3. Interpretation for actual primes

At any scaling D, if all prescribed endpoints are primes above 180m+1 then the pattern is admissible: any prime not exceeding the number of endpoints that covers all classes would have to equal one of those endpoints. Thus any sufficiently far actual realization requires D >= exp((kappa+o(1))m). If Cramér's gap bound holds, max gap is O(log^2 X) below X. Since each gap in a dilation is at least D, this gives the conditional shape-specific upper bound
```
m <= (2/kappa + o(1)) log log X.
```
This does not rule out general prime-gap runs or prove Cramér or Gilbreath.

Conversely, conditional on Dickson's prime-tuple conjecture, each fixed admissible dilated word occurs arbitrarily far as **consecutive** primes. For each missing interior integer offset choose a distinct prime larger than the whole span, and use CRT to force that missing slot composite. These guards miss every desired endpoint, so after taking the CRT progression the desired linear forms are still admissible; apply Dickson to them. Thus no extra scaling is needed merely to enforce consecutiveness, conditional on Dickson. The conditional occurrence is for each fixed m and supplies no bound on the first occurrence.

## Exact residue replay

Use the physical `blocks` of the mandatory-clock source. Integer accumulation gives the certified enclosure 29.339769736040 < kappa < 29.339769736042.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, M=10010, L=10n**12n;
let W=[[]];
for(const B of blocks)W=W.flatMap(w=>B.map(v=>[...w,...v]));
W=W.map(w=>new Set(w.map(x=>x/6)));
const O=[...W[0]].filter(o=>W.every(w=>w.has(o)));
const opt=[...new Set(W.flatMap(w=>[...w]))].filter(o=>!O.includes(o));
if(W.length!==108||O.length!==144||opt.length!==77||
   opt.some(o=>W.filter(w=>w.has(o)).length>72))throw Error("offset weights");
let acc=0n,n=0n;
for(let a=1;a<M;a++)if(gcd(a,M)===1){
 const v=O.map(o=>o===M?M:a*o%M).sort((x,y)=>x-y);
 const d=Math.max(...v.slice(1).map((x,i)=>x-v[i]));
 acc+=BigInt(M)*L/BigInt(d); n++;
}
if(n!==2880n||acc!==84498536839796772n)throw Error("clock average");
```

Other atlas inputs: [coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md), [sieve interactions on physical labels](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/signed-sieve-bipartite-covers.md), and [depth-selected bank re-entry](https://github.com/eliottcassidy2000/abstract-structures/blob/cfa6f02c7c01af53678db9b6ffbd02f1bec0b4bd/abstract-concepts/depth-selected-hub-bank-reentry.md).

## Two words achieve the sharp rate, but one cannot

In the mixed-radix enumeration below, word IDs 0 and 107 share **only** the 144 mandatory offsets. The two letters thus avoid every optional endpoint with probability at least 1/2. Run the same argument using these two letters independently rather than 108, with delta=2^(-77). The sharp constant and the O(log^2 m) synchronization overhead both hold with this fixed two-word alphabet. There are exactly 16 unordered pairs with common offsets equal to O.

For one fixed word W repeated m times, there is no synchronization problem: its exact minimal dilation consists of the primes for which the translated repetitions cover a complete residue field. The same gap calculation, now on all 181 offsets of W, gives the logarithmic rate kappa(W)=avg_a M/d_W(a). Even allowing the repeated word to change with m, the finite alphabet implies that the best asymptotic rate is min_W kappa(W). Word ID 26 uniquely minimizes it, at 35.84099107172…, strictly above the unrestricted rate. Hence a two-word alphabet is necessary and sufficient for the optimal exponential rate, not just for a small-depth witness.

Append this to the preceding integer replay:
```js
const common=new Set(O);
let pairs=0;
for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++)
 if([...W[i]].every(o=>common.has(o)||!W[j].has(o)))pairs++;
if(pairs!==16||[...W[0]].some(o=>!common.has(o)&&W[107].has(o)))
 throw Error("two-letter intersection");
const units=Array.from({length:M-1},(_,i)=>i+1).filter(a=>gcd(a,M)===1);
const Q=W.map((w,i)=>{
 let b=0n;
 for(const a of units){
  const v=[...w].map(o=>o===M?M:a*o%M).sort((x,y)=>x-y);
  const d=Math.max(...v.slice(1).map((x,j)=>x-v[j]));
  b+=BigInt(M)*L/BigInt(d);
 }
 return [i,b];
}).sort((x,y)=>x[1]<y[1]?-1:x[1]>y[1]?1:0);
if(Q[0][0]!==26||Q[0][1]/n!==35840991071723n||Q[1][1]-Q[0][1]<=n)
 throw Error("one-letter optimum");
```
