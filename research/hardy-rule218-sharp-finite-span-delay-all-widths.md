# Rule 218: sharp finite-seed delay at every exact span

Let n be the exact occupied span of a mixed-parity finite seed (normalize its endpoints to 0 and D=n−1). Let J(g) be the least odd integer ≥(g+1)/2 for odd g. The latest first 111 row in the Rule 90 orbit is:

* **Even n:** J(n−1), uniquely attained by just the two endpoints.
* **Odd n≥5:** J(g), where g is the largest odd integer ≤(n−1)/2.
* **n=3:** 0, since the only mixed seed is 111. There is no mixed seed of span 1.

Rule 218 first differs one update after this row. This proves the exact worst-span bounds suggested by the [width-27 census](https://github.com/eliottcassidy2000/math/blob/0ea9d1024493d0d2a6c9bda306859957c4301a0b/research/hardy-rule218-exact-even-odd-width-census-through27.md), including interleaved parity rails.

## A uniform closest-pair bound

Let δ=2d+1 be the least opposite-parity gap, and choose a closest pair a,b=a+δ. After d Rule 90 updates the sites i=a+d and i+1 are both 1. In fact their dependency intervals are [a,b−1] and [a+1,b], which each contain a single pulse: any interior occupied site would violate minimality of δ. Each is at an extreme coefficient.

Compare the row with the stationary period-three word …110… placing its adjacent ones at i and i+1. If either row flank i−1 or i+2 sees a first outward defect within distance h≤2, the [stationary-wall argument](https://github.com/eliottcassidy2000/math/blob/19781d8d317477264fc4fdeec874e4ae58d0d62b/research/hadamard-rule218-all-mixed-seeds-stationary-110-wall.md) forces a 111 within two further steps. At the first defect's arrival at that flank there is a unique extreme causal contribution, and neither marked middle site is reached yet.

* If δ≥5, the bit at i+4 is zero, because every same-parity seed capable of contributing lies in [a+4,b+3], strictly less than δ from the opposite-parity pulse b. The stationary word expects 1 there. That is two sites beyond the right flank.
* If δ=3, choose the pair with leftmost a. The left candidate i−3=a−2 at row 1 is zero: its only inputs a−3 and a−1 are absent by that choice and minimality, respectively. The stationary word expects 1 there, two sites beyond the left flank.
* If δ=1, again choose the pair with leftmost a. At time zero the stationary word expects two ones at i−3,i−2. At least one is absent, since otherwise an earlier adjacent pair exists.

Thus the first triple is always by row **d+2**, without any separation assumption.

One improvement is needed at a sharp boundary. At row d+1, the candidate triple centered at i has its other two entries equal to one and its remaining entry is (d+1 mod 2) XOR x(a−2), where x denotes the original seed. To check this, at the right and middle sites the two inward extreme contributions are from a and b. Possible extra inputs a−1 and b+1 are forbidden by nearest-pair minimality for δ≥3. The remaining site i−1 receives the first interior coefficient d+1 from a and the extreme coefficient from a−2; there are no other inputs of the correct parity in its interval. The reflected candidate uses x(b+2). In particular, if d is even and the left pulse is the leftmost seed, or the right pulse is the rightmost seed, the triple occurs by row d+1. If d is odd and either outward distance-two input is occupied, the corresponding candidate also fires at d+1.

## Exact span upper bounds and sharp seeds

For even n≥8 let D=2m+1. If δ≤D−4, the uniform bound is ≤m, strictly below J(D). If δ=D−2, it is ≤m+1. This can tie J(D) only when m is even. In that case d=m−1 is odd. No seed is between the chosen two pulses, and the total outside span is two. A one-site outward extension is impossible by minimality, so one outward distance-two input is occupied. The preceding gate fires early, so this case also misses the maximum. If δ=D, there are only the two endpoints, with first triple J(D) by the two-pulse law.

For odd n≥15 the endpoints have the same parity. Every opposite-parity pulse is separated from both endpoints by at least δ, so δ≤g. When δ≤g−2 the uniform bound is already ≤J(g). For δ=g the same bound is one too large only if d is even. The interval [g,D−g] then contains an opposite-parity pulse at one of its ends: it has length at most two, and its admissible sites are exactly its ends. This gives a closest pair using an actual occupied endpoint, where the improved gate applies. The three-pulse construction {0,g,D} from the census paper attains J(g); a window through that time cannot see all three causal cones. The even spans 2,4,6 and odd spans 3,5,7,9,11,13 follow by the short exhaustive replay below, using the same normalization. For odd n≥7 the upper-bound proof alone is unchanged.

## Small-span replay

~~~js

function run(n){
 let best=0,wins=[],hist=Array(n+10).fill(0),count=0;
 const high=2**(n-1),end=2**n,odd=0xaaaaaaaa,even=0x55555555,pad=BigInt((n>>1)+6);
 for(let w=high+1;w<end;w+=2){
  if(!(w&odd)||!(w&even))continue;
  count++;let t=0,s=BigInt(w)<<pad;
  while(!(s&(s>>1n)&(s>>2n))){
   s=(s<<1n)^(s>>1n);t++;if(t>Number(pad))throw Error("padding");
  }
  hist[t]++;
  if(t>best){best=t;wins=[];}
  if(t===best)wins.push(w);
 }
 return {n,best,count,hist:hist.slice(0,best+1),number:wins.length,wins:wins.slice(0,100)};
}

const test=Array.from({length:12},(_,k)=>run(2+k));
const best=[1,0,3,1,3,3,5,3,5,3,7,3];
if(test.some((r,k)=>r.best!==best[k]||(r.n%2===0&&r.number!==1))) throw Error(JSON.stringify(test));
console.log(test);
~~~

This result is about the public finite Rule 90/218 comparison; it does not bound Rule 30's singleton orbit or Gilbreath's prime-input differences.
