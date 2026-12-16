# The mod-5 and mod-9 Collatz clocks repel for one hop and rebound at two

Fix ε=±1, let n_i be the odd states, and h_i=v₂(3n_i+ε) their hop lengths. A_i means both dynamical table orders 4n_i+ε and 4n_(i+1)+ε are divisible by 5; B_i is the analogous mod-9 mark. This extends the [deep-mark loss bound](https://github.com/eliottcassidy2000/math/blob/8bd77dd766db17ec9657e53e3fef7e8325b6779f/research/collatz-persistent-mod-three-occupancy-and-deep-mark-losses.md) and the [marked table quotient](https://github.com/eliottcassidy2000/math/blob/665219aac3738d671c15a2aa1cf183f930323b96/research/collatz-two-sided-table-exact-overlap.md).

For **natural density over odd seeds**, for every fixed i≥2 on either rail,
```
a = P(A_i)=4/75,    b = P(B_i)=128/3969.
P(A_i B_(i+j)) = 0 (j=0,1), 2ab (j=2), ab (j≥3).
P(B_i A_(i+j)) = 0 (j=0), ab (j≥1).
```
The lag-2 rebound is directional. This is not a frequency claim along one fixed infinite orbit.

## Proof

Use the sign-normalized table residue Y_i=ε(4n_i+ε). Its exact recursion is
```
Y_(i+1) = 2^(-h_i) (3Y_i+1) + 1.
```
For modular reads the divisions are by units. A finite prescribed valuation vector of sum H specifies one odd residue mod 2^(H+1): adding that modulus to a seed preserves the vector and changes its final odd value by 2·3^i, which makes the next valuation a single further cylinder. Consequently the valuations have independent geometric weights P(h_i=r)=2^(-r). The initial residue Y_0 mod 45 is uniform and independent of all these finite cylinders by CRT. These are identities for natural density: truncate the finitely many valuations, then bound the omitted tail by the sum of their geometric tails (or partition by the first valuation to exceed the cutoff).

Mod 5, each hop is a permutation for fixed h. Therefore conditional on the full finite valuation word and the original residue mod 9, Y_i mod 5 is still uniform. A_i requires Y_i=0 mod 5 and h_i=2 mod 4, giving a=(1/5)(4/15).

Mod 3, Y_(i+1) is 0 for odd h_i and 2 for even h_i. Thus for i≥2 the event Y_i=0 mod 9 only depends on h_(i−2) and h_(i−1):
* if h_(i−2) is odd, require h_(i−1)=3 mod 6;
* if h_(i−2) is even, require h_(i−1)=1 mod 6.

The two clocks have respective probabilities 8/63 and 32/63, giving P(Y_i=0 mod 9)=(2/3)(8/63)+(1/3)(32/63)=16/63. At Y_i=0 the B_i condition is h_i=3 mod 6, giving b.

Conditioning on A_i makes h_i even but leaves every other valuation unbiased, because the extra mod-5 test costs exactly 1/5 for every compatible word. Therefore B_i cannot hold (it wants h_i odd), and B_(i+1) is impossible (its source is 2 mod 3). At i+2 the conditional mod-9 source probability is 32/63, exactly twice its unconditional value; its departure clock is unchanged. From lag 3 on the three valuations determining B no longer include h_i. In the reverse direction, B_i tests only older valuations and the current valuation, so a future A has its ordinary probability: its mod-5 condition costs 1/5 irrespective of the entire word, and its own valuation is independent of B_i. This proves all claims.

## What survives on a single trajectory

The lag-0 and lag-1 exclusions are deterministic. In particular if a mod-5 hop is followed two hops later by a mod-9 hop, the intervening valuation must be 1 mod 6. The weight-budget versions of the individual deep-mark bounds can be added in the same ledger without double counting: among N hops the total halving time is at least N+#A+2#B, because these marked hops are disjoint and respectively cost at least 2 and 3 halvings. For any fixed nonrepeating orbit the signed-product bound then gives #A+2#B ≤ (log₂3−1)N−log₂(n_N/n_0)+O(1). The sharper probabilities above do not transfer to that deterministic trajectory constraint. As another check on the density model, the counts of A and B on a common length-N post-transient block have covariance −(N+1)ab for N≥2, by summing the directional lag laws.

## Integer-weight replay

Group the geometric valuation law by h mod 12, the period of 2 mod 45. The numerator weight of h=r mod 12 is 2^(12−r) over 4095. The replay propagates these exact weights through the 45-state graph; indices 0 and 1 are discarded before testing.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const frac=(a,b)=>{const d=gcd(a,b);return [a/d,b/d].join('/');};
const period=4095n, edges=[];
for(let y=0;y<45;y++){
 edges[y]=[];
 for(let h=1;h<=12;h++){
  const next=(1+((3*y+1)*2**((12-h)%12)))%45;
  edges[y].push([next,2n**BigInt(12-h),y%5===0&&next%5===0,y%9===0&&next%9===0]);
 }
}
function frequency(cond,len){
 let v=Array(45).fill(1n);
 for(let t=0;t<len;t++){
  const n=Array(45).fill(0n);
  for(let y=0;y<45;y++)for(const [x,p,a,b] of edges[y])
   if(!cond[t]||cond[t](a,b))n[x]+=p*v[y];
  v=n;
 }
 return frac(v.reduce((a,b)=>a+b,0n),45n*period**BigInt(len));
}
const A=(a,b)=>a,B=(a,b)=>b;
const both=(two,lag)=>{
 let c={2:two?B:A};
 c[2+lag]=lag?(two?A:B):((a,b)=>a&&b);
 return frequency(c,3+lag);
};
console.log(frequency({2:A},3),frequency({2:B},3));
console.log([0,1,2,3,4].map(i=>both(false,i)));
console.log([0,1,2,3,4].map(i=>both(true,i)));
```
