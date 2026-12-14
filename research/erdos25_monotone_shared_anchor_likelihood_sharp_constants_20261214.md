# Monotone tape events halve the log-log overlap exponent

[Hardy's sharp unrestricted distortion](https://github.com/eliottcassidy2000/math/commit/ee4ada0154827a4eaa4c6c73acf53e13622b341d) compares k distinct rational-anchor valuation tapes read at one Haar integer (law P) to tapes read at independent Haar integers (law Q). The unrestricted worst-case ratio at Q-mass delta grows as (log log(1/delta))^(k-1). If the event is coordinatewise upward-closed, the exact exponent drops to (k-1)/2. For downward-closed events the ratio stays bounded, with a sharp limiting constant. These are statements about tape measures, not about arithmetic startup.

Let B_p^+ and B_p^- be the local suprema of P_p(A)/Q_p(A) over nonempty increasing and decreasing local events, respectively. Include nonintegral or first-digit-colliding anchors and primes at most k in a finite exceptional set F. At other primes, put s=1-1/p. Then
```
B_p^+ = (k/p)/(1-s^k),
B_p^- = 1/[s^(k-1)(1+(k-1)/p)] .
```
It follows that the sharp equivalents at mass delta are
```
sup_increasing P(A) ~ C_+ delta (log log(1/delta))^((k-1)/2),
sup_decreasing P(A) ~ C_- delta,
C_+ = exp(((k-1)/2) gamma) product_p [B_p^+ (1-1/p)^((k-1)/2)],
C_- = product_p B_p^- .
```
Both displayed products converge to finite positive values. The extrema are asymptotic for every small delta, not just selected cylinder masses.

## Generic local optimal events

At a generic prime the shared law is supported on the origin and the k positive axes, with mass 1-k/p at the origin. If an up-set contains the origin it is whole. Otherwise on axis i it has a lower threshold with positive-tail probability q_i in [0,1/p]. Its shared mass is S=sum q_i. Its independent mass is at least 1-product(1-q_i), since it must contain the union of those thresholds. The ratio is nondecreasing in each q_i: for the derivative in q_i, let A=product_(j!=i)(1-q_j), then the numerator is 1-A-A sum_(j!=i)q_j>=0 by 1/A>=1+sum q_j. The maximizing choice takes every q_i=1/p; the event is **at least one positive flag**, not exactly one.

For a down-set the origin must be present. Let a_i in [0,1/p] be the accepted positive mass on axis i. The shared mass is 1-k/p+sum a_i. Its independent mass is at least s^(k-1)(s+sum a_i), by counting just the origin and accepted axes. The ratio increases with sum a_i (since s>=1-k/p) and is attained by **at most one positive flag**. The local expansions are B_p^+=1+(k-1)/(2p)+O_k(p^(-2)) and B_p^-=1+O_k(p^(-2)).

## Exceptional constants are finite local calculations

Choose a truncation M above all pairwise agreement depths of the p-integral anchors at that prime, and replace every valuation by its minimum with M. Whenever a coordinate equals M, reconstruct its deeper valuation by adding an independent geometric tail. This reconstructs Q_p, by product structure. It also reconstructs P_p, because at most one anchor reaches M and its deeper geometric tail is independent of the retained state. For any fixed choices of the auxiliary geometric tails, the map from the truncated valuations to reconstructed valuations is coordinatewise monotone. The full-event ratio is consequently bounded by the best ratio on the finite truncated state space (integrate the corresponding inequality over the auxiliary tails). The reverse bound holds by pulling back a finite event. Thus the exceptional constants are exact finite optimizations over the increasing or decreasing sets of the truncated trie.

## Global upper and lower bounds

At the head primes through y use the local inequalities successively on sections; sections of a monotone event in each retained coordinate remain monotone. Then apply Hölder to the raw tail likelihood against the event under Q. The [moving-moment estimate](https://github.com/eliottcassidy2000/math/commit/ee4ada0154827a4eaa4c6c73acf53e13622b341d) gives tail L^y norm at most exp(O_k(1/y)) after all exceptional primes are in the head. Hence the head product is multiplied by at most delta^(-1/y) exp(O_k(1/y)) in the ratio. For increasing sets take y=log(1/delta) log log(1/delta) and apply Mertens. For decreasing sets send y to infinity for each fixed delta, giving P(A)<=C_- Q(A) throughout.

For the increasing lower bound choose maximizing exceptional events and the OR of all positive flags at each generic prime up through y. The Q-mass delta_y has log(1/delta_y)~y by the prime number theorem. For any small delta, take the last generic prime before this head cylinder would fall below delta; the next logarithmic decrement is O(log y), so log y~log log(1/delta). To hit **exactly** delta without losing the ratio or monotonicity, use an independent tail event on just one anchor. Its marginal law is identical under P and Q. On the remaining generic primes enumerate flags into a binary real sum with weights 2^(-j). This increasing variable has no atoms, since each prescribed flag sequence has probability zero by the divergent reciprocal sum, and binary expansions have at most two representations. An upper level set can therefore calibrate to any prescribed tail probability. For the decreasing lower bound take a fixed maximizing head of arbitrary length and calibrate with a lower level set of the same variable. Let delta go to zero and then length go to infinity.

The monotone improvement does **not** automatically apply to the error set U_K minus U in the [overlapping Ferrers enclosure](https://github.com/eliottcassidy2000/abstract-structures/commit/fbff47c159b988479838739dcaf68e68f45c7640): a difference of two increasing sets is usually not monotone. Nor does either extremizing cylinder supply an activated-boards counterexample. The new distinction is the precise cost of requiring monotonicity in the actual valuation coordinates.

## Small exact pattern check

Flag-level exhaustive checks over 197,415 nonempty sets at p=5,7,11 and k=2,3,4 reproduce both local extrema. The threshold calculation above covers all depths, not just flags.
```js
let checked=0;for(let p of [5,7,11])for(let k of [2,3,4]){
 let n=2**k,bu=1,bd=1;
 for(let E=1;E<2**n;E++){
  let up=true,down=true,P=0,Q=0;
  for(let x=0;x<n;x++)if(E>>x&1){
   let w=x.toString(2).replaceAll("0","").length;
   P+=(w===0?1-k/p:w===1?1/p:0);Q+=(1/p)**w*(1-1/p)**(k-w);
   for(let j=0;j<k;j++){if(!(E>>(x|(1<<j))&1))up=false;if(!(E>>(x&~(1<<j))&1))down=false}
  }
  if(up)bu=Math.max(bu,P/Q);if(down)bd=Math.max(bd,P/Q);
  checked++;
 }
 if(Math.abs(bu-(k/p)/(1-(1-1/p)**k))>1e-10||Math.abs(bd-1/((1-1/p)**(k-1)*(1+(k-1)/p)))>1e-10)throw Error([p,k,bu,bd]);
}console.log({checked});
```
