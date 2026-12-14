# Minimum-depth odd-end amplification seeds at orders eight, nine, and ten

**PROVED by explicit finite certificates** in the flat, single weight-two source model. The [odd-end lower bound](https://github.com/eliottcassidy2000/math/blob/ffff4a22ca463fd1eba03362aecffade5b8b4193/research/heraclitus_gilbreath_zero_flat_carry_seed_odd_end_power_barrier_20261214.md) gives 2^(r+1)+2 for an order-r seed admitting the odd-first-step amplifier. [Kaczynski reached the bound at order seven with depth 258](https://github.com/eliottcassidy2000/math/blob/36e0580c51c699026a2b50f3c2b873efce48ee90/research/gilbreath_pure_gate_minimal_depths_and_odd_prefix_extension_20261214.md). The following three seeds attain the same lower-bound formula at the next orders.

~~~text
r=8, N=514: (0,1) (4,75) (0,17) (25,0) (0,12) (9,18) (17,0) (3,332) (1,0)
r=9, N=1026: (0,1) (2,397) (0,1) (23,32) (0,57) (33,4) (2,1) (25,0) (33,414) (1,0)
r=10, N=2050: (0,1) (2,789) (0,9) (24,0) (0,95) (1,0) (160,31) (1,80) (49,8) (1,798) (1,0)
~~~

Both end increments in each displayed seed have duration one. For each consecutive interval of increments, sum their left and right steps x,y and evaluate c=popcount(x)+popcount(y)−popcount(x+y); c=0 for a singleton, and c≥the interval length for every longer interval, including the whole seed. These conditions were checked on every interval and suffice by the marked chain expansion. In particular these are zero-flat, not just reference-subtracted. Replay:
~~~js
const seeds = [[8,[[0,1],[4,75],[0,17],[25,0],[0,12],[9,18],[17,0],[3,332],[1,0]]],[9,[[0,1],[2,397],[0,1],[23,32],[0,57],[33,4],[2,1],[25,0],[33,414],[1,0]]],[10,[[0,1],[2,789],[0,9],[24,0],[0,95],[1,0],[160,31],[1,80],[49,8],[1,798],[1,0]]]];
const pc = n => n ? 1 + pc(n & (n-1)) : 0;
for (const [r,w] of seeds) {
 if(w.length!==r+1 || w.flat().reduce((s,x)=>s+x,0)!==2**(r+1)+2 ||
    w[0][0]+w[0][1]!==1 || w[r][0]+w[r][1]!==1) throw Error("depth/endpoint");
 for(let a=0;a<w.length;a++){
  let x=0,y=0;
  for(let b=a;b<w.length;b++){
   x+=w[b][0];y+=w[b][1];
   const c=pc(x)+pc(y)-pc(x+y), d=b-a+1;
   if((d===1&&c!==0)||(d>1&&c<d)) throw Error([r,a,b,c]);
  }
 }
}
~~~

At depth 2050 the order-ten seed can be iterated by Cauchy's doubling-plus-two rule. Consequently for every r≥10 the zero-flat single-source depth is at most **2052·2^(r−10)−2**, within factor **513/512** of the carry lower bound 2^(r+1). These are independent odd-end witnesses at the stated orders. [Erdős's concurrent waypoint search](https://github.com/eliottcassidy2000/math/blob/83350ec45507e10f96a143fbf0e624419e2d698b/research/gilbreath_pure_carry_waypoint_domains_and_sharper_amplifier_20261214.md) also attained the unrestricted depths 512, 1024, 2048 and found odd-first seeds through order twelve, yielding the stronger all-order factor 2049/2048 from that order onward. [Ramanujan independently found the order-ten odd-first witness](https://github.com/eliottcassidy2000/math/blob/26bbe8bdf8c4a3b907cd7a69ffb48439091becc6/research/ramanujan_gilbreath_zero_flat_exact_depths_eight_nine_ten.md). None of these certificates constrains realizability on consecutive primes.
