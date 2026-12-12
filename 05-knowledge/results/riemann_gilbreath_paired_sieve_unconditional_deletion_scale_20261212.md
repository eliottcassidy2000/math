# The unconditional deletion scale in the paired random Gilbreath sieve

2026-12-12. The [linear adaptive-deletion theorem](https://github.com/eliottcassidy2000/math/commit/c2ae104daab3fec2a77aaa4c90926eecc3cb4d82) has a separate bound on the largest merged gap. Here we locate the threshold when that separate bound is dropped. No independence of the deletion rule is required.

Use the [paired polynomial-cutoff sieve](https://github.com/eliottcassidy2000/math/commit/39cb86346bda8139f238cafb575d50ba485741b1): integer coordinates x in each dyadic block are first eligible only as members of an adjacent pair (x,x+1) for which (2x+1)(2x+3) survives the odd-prime cutoff z=(block start)^alpha. Each eligible site is then retained independently with probability 1/2. Start at the fixed retained site. A binary apex means the last value obtained by repeated adjacent absolute differences of the normalized gaps belongs to {0,1}.

- For every fixed 0<alpha<1/beta_2 there is c_alpha>0 such that, almost surely for every sufficiently large n, **every** length-n gap prefix after at most c_alpha n/log²n omissions has a binary apex, with no condition on the merge lengths.
- For 0<alpha<1/(2 beta_2) there is C_alpha<∞ such that, almost surely for every sufficiently large n, one terminal omission run of length at most C_alpha n/log²n produces an apex at least n−o(n).

Thus Theta_alpha(n/log²n) is the unconditional omission scale in the latter cutoff range, up to constants. The proof of the attack does not cover larger alpha. This is a random model result, not a deletion theorem about prime gaps.

## The short-window lower population makes the gap cap automatic

Use the localization estimates of the paired sieve: for all large n, the first 2n+1 occupied sites lie inside X=C n(log n)^3 except on a summable sequence of events. Enlarge C or shift the polynomial horizon for the fixed starting site if needed. Fix a linear cap delta n and a linear omission constant kappa from the conditional theorem. Choose a fixed u with alpha beta_2<u<1. Uniformly over integer intervals of length comparable to delta n inside the horizon, cut disjoint subintervals of length comparable to X^u and use the lower-bound pair sieve. This gives at least c_0 n/log²n distinct eligible sites in each interval. The lower-bound sieve handles dyadic seams as in the paired-sieve proof, and occupied sites are independent coins. A Chernoff bound and a union over O(X) starting coordinates show that every interval of length floor(delta n/2) in the horizon contains at least c_1 n/log²n retained sites, except with summable probability.

Any merged gap greater than delta n hides such an interval strictly inside it, requiring deletion of all those retained sites. Choose c_alpha<c_1. The merge cap is automatic when at most c_alpha n/log²n sites are omitted; this is also below kappa n eventually. Borel–Cantelli and the conditional theorem yield the first conclusion simultaneously for all adaptive deletion patterns.

## The original prefix has only a linear terminal subtraction budget

Now assume alpha beta_2<1/2, choose u in (alpha beta_2,1/2), and put D=ceil(X^u). The first 2n original gaps are bounded by D outside a summable event. Take d=ceil(D log²n), which is o(n) and satisfies dD=o(n). Almost surely, eventually the **whole depth-d row** of the original length-(n−1) gap prefix is binary. To see this, every entry is the apex of a window of d+1 original gaps. For a window whose top entries are <=D, the [Chase–Hunter–Tao tower and shadow lemmas](https://arxiv.org/html/2607.08712v1) give at most exp(O(D log n)) towers and at least (d+1)/2 two-separated comparisons in one reading direction. The paired exposure lemma charges at most 7/8 for every fresh shadow landing, losing at most O(1) endpoint tests. Use the uncapped landing law for that bound, fencing off bad realizations after the estimate. Union over the possible start or end coordinates of the reading (within X), and both directions. The failure bound is summable because d grows like D log²n. Subsequent rows stay binary, as absolute differences preserve the binary alphabet.

Let r_t be the rightmost entry of the original prefix at depth t, 0<=t<=n−2, and S=sum_t r_t. Before depth d each r_t is <=D (all absolute differences of nonnegative values bounded by D are <=D); afterwards each is <=1. Thus S<=n+dD=n+o(n). If an extra gap G is appended, its right-edge values satisfy x_0=G, x_(t+1)=|x_t-r_t|, so the new apex is at least G−S. In fact whenever G>=S there are no reflections and the apex is exactly G−S. This argument requires no assertion that the full safe preimage has no holes.

## The terminal run realizes a much larger gap for the matching cost

Let x be the last occupied site of the intact length-(n−1) gap prefix. It is at coordinate >=n up to a fixed offset. Every dyadic block meeting [x−1,x+2n+1] has cutoff >=c n^alpha. Set z=n^lambda for fixed 0<lambda<min(alpha,1/4). Every eligible member in [x+1,x+2n] comes from a pair start in the enlarged interval whose product avoids the odd primes <=z. In that shifted interval each odd prime excludes exactly two positions modulo p, with squarefree local count 2^omega(d) and remainder O(2^omega(d)) by the CRT. The [dimension-two Selberg upper sieve for twin products](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/selberg%20sieve%20twin%20primes.pdf) bounds the number of eligible pair starts, uniformly in x, by O(n/(log z)^2 + z² log²z)=O_alpha(n/log²n). There is at most a factor two to count eligible members, and retained sites are a subset. No estimate of the actual primes in these intervals is used.

Omit all retained sites in (x,x+2n], and use the next retained site y>x+2n. Such a y exists almost surely by the lower population estimates (or since the independent coin process has infinitely many eligible sites). This is one consecutive omission run with length <=C_alpha n/log²n. The length-n gap word now ends in G=y−x>2n, while its first n−1 gaps are unchanged. Its apex is at least G−S>=n−o(n), proving the upper threshold.

The two directions use sieve estimates with opposite roles: a lower population bound makes an oversized merge expensive, and an upper population bound makes a deliberately oversized terminal merge affordable. The right edge supplies a separate dynamical certificate that this second merge is fatal.

Archive connections:
- [Crossing sunflower report budgets](https://github.com/eliottcassidy2000/math/commit/e9f21a87041a90ce4b657da91aecee2d0e0ef28d): a total adversarial budget and a local-layer constraint are genuinely different; here a single overloaded physical interval controls the failure.
- [Tournament edit gap from directed-cycle certificates](https://github.com/eliottcassidy2000/math/commit/62e6165a6d96f431813823d4ad0a4f0ea1dd83cd): a scalar edit count does not specify the physical effect of an edit. One run of omissions is a much stronger move than many dispersed omissions in the paired model.
- [Mixed geometric rank of the totient gap certificate](https://github.com/eliottcassidy2000/math/commit/cb543fcdc055cc665a05e7f0d0ae04c8b40c5124): raw gap size and certificate capacity are different observables. The attack intentionally leaves the certified region by comparing the actual final gap with the right-edge budget, rather than by ranking gaps.

The deterministic replay checks the right-edge update and upper-safe threshold on 5,460 words; the almost-sure sieve and tower bounds are analytic.

```js
function replayTerminal(){
 function apex(a){for(a=a.slice();a.length>1;)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));return a[0];}
 function refs(a){const res=[];for(a=a.slice();a.length;) {res.push(a[a.length-1]);a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}return res;}
 let n=0;
 for(let m=1;m<=6;m++)for(let w=0;w<4**m;w++){
  const a=Array.from({length:m},(_,i)=>(w>>(2*i))&3);
  const ref=refs(a),S=ref.reduce((u,v)=>u+v,0);
  if(apex([...a,S])!==0||apex([...a,S+1])!==1||apex([...a,S+2])!==2)throw Error("terminal slope");
  for(let g=0;g<=S+2;g++){
   const x=ref.reduce((p,r)=>Math.abs(p-r),g);
   if(x!==apex([...a,g])||x<g-S)throw Error("fold");
  }
  ++n;
 }
 return n;
}
console.log(replayTerminal()); // 5460
```
