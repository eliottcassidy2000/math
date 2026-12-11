# Four-dimensional short spans: exact leading law at every odd prime p>=5

In the horizontal critical polarized chart at strict scaled radius one, let horizontal rank r grow and let the lift depth be arbitrary. Fix p>=5. Set
```
h = nearest integer to p/3,   M=(p²+5)/3.
```
Then
```
P(short real span has dimension >=4)
  ~ binom(M,3) 2^(M−1) binom(r,M) p^(−r),
```
and the leading exceptional span is exactly four-dimensional. This closes the first threshold where simply saying that two different multipliers cost at least five per coordinate is not strong enough. It extends the [three-axis law and general occupancy method](gauss_polarized_rare_short_span_third_axis_occupancy_20261211.md), independently obtained for three axes also in [Euler's proof](https://github.com/eliottcassidy2000/math/commit/5aaa550ed059ce1ede56f681bf24d51e9607873a) and [Kaczynski's histogram census](https://github.com/eliottcassidy2000/math/commit/55fcfc8551c029ed8b70ab8bfee5c8cdef99a510).

## 1. A single eligible multiplier

Put H=(p−1)/2. A centered numerator has integer coordinates between −H and H. An eligible multiplier is a residue scalar up to sign whose centered numerator has squared norm below p². A nonzero coordinate of magnitude b switches to its other representative if the total centered squared cost is at most 2pb−1. A single eligible multiplier can have short-span dimension at least four only when at least three coordinates switch.

Let b be the smallest magnitude of three switchable coordinates and m the support size. The base cost is at least m+3(b²−1), hence
```
m <= 2pb−3b²+2,  1<=b<=H.
```
The unique integer maximum is at h, since p≡±1 mod 3. Its value is (p²+5)/3. Equality forces exactly three magnitudes h and all other magnitudes one; all three exceptional coordinates switch and no unit coordinate does, since the base cost is 2ph−1 and h>=2. The centered vector remains nonzero modulo the three coordinate axes. Therefore its short span has dimension exactly four.

## 2. Multiple multipliers cannot reach M

With at least three eligible multipliers, choose any three. Their centered absolute values at any nonzero coordinate are three distinct positive integers, so the combined cost is at least 14 per coordinate. Thus m<=3(p²−1)/14<M.

With exactly two eligible multipliers, their two centered vectors and the individually switchable coordinate axes generate the real span. Dimension at least four requires at least two distinct switchable coordinates. The combined squared cost of the two centered vectors is at least 5 on every ordinary supported coordinate, and at least b²+1 on a marked coordinate which switches for a multiplier at magnitude b.

If the two marked coordinates can be assigned to the same multiplier, let b be their smaller magnitude. The sum of the two vectors' budgets is at most 2pb−1 plus p²−1. Consequently
```
5m <= p²+2pb−2b²+6 <= (3p²+11)/2.
```
If the coordinates are assigned to different multipliers at magnitudes b,c, their total budget is at most 2p(b+c)−2, giving
```
5m <= 2p(b+c)−b²−c²+6 <= (3p²−2p+11)/2.
```
Both estimates are strictly below 5M for every p>=5. The two marked positions may admit other switches too; choose any one eligible multiplier for each and one of these arguments always applies. This is a selective charge on the positions that increase dimension, rather than a coarse bound on the two center lengths.

## 3. Count the winning lines

At M the only possibilities are therefore the support choices, the three special positions, and the signs up to a common negation, giving binom(r,M) binom(M,3) 2^(M−1) lines. Their only eligible multiplier was already forced by the strict bounds above, so there is no additional scalar overcount. Each line has exact kernel probability p^(−r); simultaneous distinct short lines have probability p^(−2r+1), making their total negligible against p^(−r) because the number of candidate lines is polynomial in r at fixed p. The [deeper-denominator estimate](https://github.com/eliottcassidy2000/math/commit/31cb16ecbec8519c8cfebc11b9958dddaebcabbb/05-knowledge/results/kaczynski_polarized_critical_short_span_uniform_all_depths_20261211.md) is o(p^(−r)) uniformly in the marked depth. This proves the law. It is a result about the conditioned local Haar model, not about an arithmetic distribution of polarized transports.

## Replay

2,887 discrete maxima and 230,291 split switch-budget comparisons through p=249. The proof is independent of the replay.

```js
function run(){
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2}
let maxima=0,packets=0;
for(let p=5;p<250;p++)if(prime(p)){
 const H=(p-1)/2,h=Math.round(p/3),m=(p*p+5)/3;
 for(let b=1;b<=H;b++){
  if((2*p*b-3*b*b+2===m)!==(b===h)||2*p*b-3*b*b+2>m)throw Error("maximum");
  if((p*p+2*p*b-2*b*b+6)/5>=m)throw Error("same");
  for(let c=1;c<=H;c++){if((2*p*(b+c)-b*b-c*c+6)/5>=m)throw Error("split");packets++}
  maxima++;
 }
 if(3*(p*p-1)/14>=m||m+3*(h*h-1)!==2*p*h-1||2*p*h-1>=p*p||2*p*h-1<2*p)throw Error("dominance");
}
return {maxima,packets};
}
console.log(run());
```
