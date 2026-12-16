# Shared-support ternary places beat one-orientation binary on the long-run reserve

[Ramanujan's compatible overlap](https://github.com/eliottcassidy2000/math/blob/0915beb3571f8bc11f94249f3047218f2629eaed/research/ramanujan-gilbreath-opposite-dyadic-switch-sharp-shared-support.md) saves half of one switch when *either sign* is offered. Instead of using that only at a top binary bit, use it at each place in a balanced **ternary** bank. In the frozen Newton-moment model and fixed grade r, an interval of H consecutive integer payments can be supported on
~~~
(3 / (2 log_2 3)) · 2^r log_2 H + O_r(1)
~~~
reserved sites, with a host interval of length O_r(H^(1/r)+log H). The relative leading reserve is about 0.9464 of a minimal one-orientation product-binary bank, about **5.36% fewer sites**. This is an asymptotic comparison of those two methods, not a global lower bound. No fit to the existing octic or nonic rounding data is claimed.

## One common board for both signs of a trit

For a positive radix b≥2 and each sufficiently high place d, choose r distinct nonnegative exponents summing to d. They can be kept within a bounded distance (depending on r) from d/r: start with 0,1,…,r−1 and distribute the surplus as evenly as possible, adding any remainder to the largest positions. Form
~~~
P(z) = ∏_(e chosen) (z^(b^e)−1),   a = b^(smallest chosen e).
~~~
Then the grade-r payment is b^d, and lower grades vanish. Only the smallest lag need not be a multiple of ba. In each fixed support slice for the other lags, P has two slots a apart and with opposite signs. Different slices have distinct bases, all divisible by ba.

For b=3 reserve P and −z^a P as alternatives. Each slice has three consecutive a-spaced sites; the common middle site has exactly the same demanded sign from the two moves. Therefore one common initial occupancy supports any of 0,+3^d,−3^d at that place, at an exact reservation cost 3·2^(r−1), with 2^r toggles if the place is used. Keep different places physically disjoint. Balanced ternary then fills the entire symmetric integer interval.

The finitely many small places can be supplied by disjoint translated copies of a literal grade-r unit (a cost depending on r only). Such a unit exists at every r for this purpose: take the ordinary distinct powers-of-two and distinct powers-of-three product masks. Their leading coefficients 2^(r(r−1)/2) and 3^(r(r−1)/2) are coprime. Use a Bézout combination and disjoint translates to prevent coefficient collisions. For the host length bound, the largest high-place footprint is O_r(b^(d/r)), and when placing another block, each of its O_r(1) reserved slots rules out only one shift per previously reserved slot. Greedy translation hence needs only O_r(log H) extra host positions over the largest span. Even with arbitrary signs the placement is free in this model, because the fit comes after the reservation. For uniformly chosen targets in a full balanced ternary range, a place is used with probability 2/3; the expected leading toggles per log_2 H are (2/(3 log_2 3))·2^r, versus (1/2)·2^r in the one-orientation binary bank.

## Why three is the best radix in this particular shared-lag family

Allow b−1 consecutive shifts t·a of P, with orientation (−1)^t, t=0,…,b−2. Within each slice their signs alternate consistently on all shared slots. Each even-shift pair of sites is disjoint from the other even shifts; likewise for odd shifts. Choose only shifts of one parity, to get a contiguous digit set of b integers (shifted by a constant), and no repeated toggles. The total reserve is exactly b·2^(r−1) per place, covering b choices. The coefficient per log_2 of covered range is minimized by b=3 since b/log b decreases to e and increases after e, with 3/log 3 < 2/log 2. This comparison concerns this path-of-alternatives architecture, not arbitrary nonproduct masks or overlapping different Taylor grades.

## Replay

The check verifies each of eight trits over grades 1–6, their exact jets and common initial signs; it then checks all 3^8 signed digit combinations for exact interval coverage.

~~~js
const ch=(x,j)=>{let a=1n;for(let i=1n;i<=j;i++)a=a*(x+1n-i)/i;return a};
for(let r=1;r<=6;r++) {
 const start=r*(r-1)/2;
 let sums=new Set([0]);
 for(let d=start;d<start+8;d++){
  const w=d-start, q=Math.floor(w/r), t=w%r;
  const lag=Array.from({length:r},(_,i)=>3n**BigInt(q+i+(i>=r-t?1:0)));
  let P=[[0n,1n]];
  for(const a of lag)P=P.flatMap(([j,e])=>[[j,-e],[j+a,e]]);
  const Q=P.map(([j,e])=>[j+lag[0],-e]);
  const M=new Map;
  for(const [j,e] of [...P,...Q]){
   if(M.has(j)&&M.get(j)!==e)throw "incompatible";
   M.set(j,e);
  }
  if(M.size!==3*2**(r-1))throw "size";
  for(const [bank,eps] of [[P,1n],[Q,-1n]])
   for(let k=0;k<=r;k++)
    if(bank.reduce((s,[j,e])=>s+e*ch(j,k),0n)!==(k===r?eps*3n**BigInt(d):0n))throw "jet";
  const z=3**(d-start);
  sums=new Set([...sums].flatMap(x=>[x-z,x,x+z]));
 }
 const mid=(3**8-1)/2;
 if(sums.size!==3**8||Math.min(...sums)!==-mid||Math.max(...sums)!==mid)throw "interval";
}
~~~

This shows a frozen capacity tradeoff. In a prescribed board the larger power-of-three lags, low-digit stencils, and simultaneous sign/height margin still have to fit.
