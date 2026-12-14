# Parabolic norm permits equal peaks at every large cap, and a logarithmic fifth tail

The earlier [four-ramp Pell solution](https://github.com/eliottcassidy2000/math/blob/45e94da926758490805b2a5dba6ec5c5f2cf5b/research/gilbreath_four_ramps_pell_hasse_cold_delay_20261214.md) fixed one norm coordinate, leaving a lacunary family. The [short fifth-ramp result](https://github.com/eliottcassidy2000/math/blob/fded85b465f1d9a02fb937dd53830dfb702474b8/research/ramanujan_gilbreath_short_fifth_ramp_breaks_double_cap.md) held one small-wheel phase fixed and got a bounded positive excess. Allow both norm coordinates to move. This gives:

1. A **unit-floor, equal-peak** four-ramp word with at least **2B−O(√B)** cold comparisons for every sufficiently large even cap B, without dilating the floor, lifting the middle valley, or using unequal peaks.
2. Infinitely many even caps B with **at least 2B+(1/32−o(1)) log B** cold comparisons, by a fifth ramp that grows logarithmically. The fifth is not a complete quadratic chart. In both statements the first hot half-height is 4.

These are unconditional admissible integer labels, not consecutive-prime occurrence or a prime-2 wall bound. Other independent all-cap four-ramp solutions already give the same main slope with [unequal marked charts](https://github.com/eliottcassidy2000/math/blob/335fb2ce43400936594d5133d6ca2d52fba1121e/research/hardy_gilbreath_four_unequal_ramps_uniform_near_double_cap_20261214.md) or [a raised valley](https://github.com/eliottcassidy2000/math/blob/ead082404326d9e9dab447d1a0028cbb9e248313/research/gilbreath_four_ramp_dilated_pell_all_caps_20261214.md). The equal-peak unit-floor constraint and logarithmic excess are the new parts.

## A polynomial norm on a null line

For any integer t set
    b = 1 + t(t−1)/2,  x=t²+1,  y=t²−2t+2.
Then 8b²−3=x²+y². This is the parabolic path on X²+Y²−8b²=−3 obtained from (1,2,1) by adding t(1,−1,0) and then t(t−1)/2 times the null vector (2,2,1). An inert odd prime cannot divide this norm: it would divide both x and y, hence 2t−1, and then 4x=5 modulo that prime. But 5 is split. Thus **all** opposite-center differences of the four equal ramps are protected at inert primes above 5. The other possible differences are 5/2 and (4b²+1)/2, as in the Pell proof.

Put P=2(b²−1). The four completed-square images have centers −1/4, P−1/4 with positive sign and P+9/4, 2P+9/4 with negative sign. At split primes equal centers give the same condition. The [Hasse character estimate in the four-ramp proof](https://github.com/eliottcassidy2000/math/blob/45e94da926758490805b2a5dba6ec5c5f2cf5b/research/gilbreath_four_ramps_pell_hasse_cold_delay_20261214.md#large-primes-via-hasse) leaves at least (p−39−10√p)/16 holes before appending extra points, also a valid lower bound in the cases of fewer distinct centers.

For four full ramps, end with half-gaps descending to 1 and then append 5. The last offset is 2P+12. Choose t divisible by the odd primes through 193, so b≡1 and P≡0 at each of them. Those wheels have the safe two-image phase checked in the earlier four-ramp proof. Parity and Hasse handle all other primes. Now the admissible caps 2b=t²−t+2 for t in this fixed progression are spaced by O(√B). Taking the largest of them up to B gives at least 2B−O(√B) cold entries while leaving both peaks equal and floor 1.

## Buy a growing fifth tail by moving the wheel modulus

After the four cold ramps ending at half-gap 1, append half-gaps 2,3,…,L+1, then L+5. The L new cold offsets lie in 2P+n(n+1), and the last offset is
    2P+(L+2)(L+3)+6.
At cap B=2b this gives exactly 2B−4+L cold comparisons as long as L+5≤b. Take L positive and divisible by 105 and put
    Y=ceil((5+√(16L+81))²),  t= product of odd primes ≤Y.
At odd primes p≤Y, P=0. Thus the **entire** fifth ascent belongs to a quadratic image already present in the four old charts, and only its one final point can use any new residue. At p=3,5,7, that endpoint is 12 mod p, the same safe phase as before. At every p≥11 up through Y the two full old images leave at least (p−5)/4>1 holes when their roots differ. This follows by expanding two character indicators: one cross sum has size 1, and removing two roots costs at most 1. If the centers coincide compatibly, a single quadratic leaves (p−1)/2 holes. At larger primes p>Y, the Hasse lower bound is strictly greater than L+1 because p−10√p>16L+55. This pays for all L new offsets and the final endpoint, even if no fifth-image control survives.

Finally log B=2 log t+o(1)=(2+o(1))Y=(32+o(1))L by the [prime number theorem](https://www.numdam.org/articles/10.24033/bsmf.545/). In particular b≥L+5 for all large L. This proves the logarithmic gain. The earlier equal fifth-ramp obstruction is not contradicted: here the fifth ramp length is tiny compared with b, and large primes are protected by hole counts rather than by completing its image.

## Three archive draws

- [Keller renewal Lorentz sidecar](https://github.com/eliottcassidy2000/math/commit/eccad42fa3be981efd7bcbf27aeb54cd79c5a6fd): retain the quadratic form, but change the orbit supplying its integer points. This suggested a null direction instead of holding one Pell coordinate fixed.
- [Golay to Leech with a sum guard](https://github.com/eliottcassidy2000/math/commit/c031160939738a1996f3fc41a88ee7bfb1398a03): the underlying norm/code is not enough, a marked integral constraint survives the passage. Here the guard is that simultaneous zeros of the norm coordinates occur only at a split prime.
- [Ostrowski covering minimum](https://github.com/eliottcassidy2000/math/commit/1f2165fa155628abb202a054c11ec5614d3bba18): lower covering cost is a different objective from classifying valid bases. Here change the small wheel as L grows instead of optimizing one fixed Pell phase forever.

## Replay

```js
for(let t=-1000n;t<=1000n;t++){
 const b=1n+t*(t-1n)/2n,x=t*t+1n,y=t*t-2n*t+2n;
 if(8n*b*b-3n!==x*x+y*y)throw Error("norm identity");
}
const ps=[],m=(a,p)=>(a%p+p)%p;
for(let p=2;p<=2000;p++)if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
for(const p of ps.filter(p=>p>2&&p<197)){
 const W=new Set([12%p]);
 for(let n=0;n<p;n++){W.add(m(n*(n+1),p));W.add(m(-n*(n+3),p));}
 if(W.size===p)throw Error("base small wheel");
}
for(const L of [105,210,315,420]){
 const Y=Math.ceil((5+Math.sqrt(16*L+81))**2);
 const z=(L+2)*(L+3)+6;
 for(const p of ps.filter(p=>p>2&&p<=Y)){
  const W=new Set([m(z,p)]);
  for(let n=0;n<p;n++){W.add(m(n*(n+1),p));W.add(m(-n*(n+3),p));}
  if(W.size===p)throw Error("tail small wheel");
 }
 if(!(Y-39-10*Math.sqrt(Y)>16*(L+1)))throw Error("large wheel threshold");
}
console.log("norm, small phases, and cutoff checked");
```
