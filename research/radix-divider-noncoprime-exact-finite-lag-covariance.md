# When the radix and divisor share factors, digit correlation has a finite delay

[The coprime-radix divider](https://github.com/eliottcassidy2000/math/blob/c1e21bad0c2cb3961e6b90a7fe555bcd49a98502/research/heraclitus-coprime-radix-divider-exact-reward-lattice.md) has all its input/output covariance at the same digit position. The following extends the exact stationary covariance to **arbitrary** b,d≥2. It concerns the raw divider, not the optimized Mondrian count or a new local limit theorem.

Start with a uniform remainder mod d and feed IID uniform base-b digits e_i. The division edge sends (r,e) bijectively to (q,r'), so each of the input and output streams separately is IID uniform without any coprimality assumption. Future inputs are independent of past outputs. At delay t≥0 put
`g=gcd(d,b^t), D=d/g, B=b^t/g, G=gcd(D,b), μ=(b−1)/2.`
Then the exact directed covariance γ_t=Cov(e_i,q_(i+t)) is
`G/(b D B) · Σ_(a=0 to b−1) (a−μ) Σ_(j=0 to (B mod b)−1) floor(((aB+j) mod b)/G).`
Thus the exact stationary covariance of the two length-k digit sums is Σ_(t<k)(k−t)γ_t. If m is the first exponent for which gcd(d,b^m) contains every prime-power factor of d supported on b, then γ_t=0 for t≥m+1. The formula becomes a fixed finite rational generator, and gives the coprime result at t=0. In base 6 with divisor 2 the nonzero lags are **4/3 and 3/4**; with divisor 18 they are **3/4 and 4/3 at lags 1 and 2**. In binary, dividing by 20 has zero same-position covariance: the entire **1/20** covariance is at delay two.

**Proof.** Fix the initial digit a and write the intervening t digits as U, uniform on [0,b^t). The last output is floor((b^(t+1)r+a b^t+U)/d) mod b. Reduction modulo bd preserves that digit. The term b^(t+1)r is uniform on a coset subgroup with spacing bg. Write the coset representative as gy+z, 0≤z<g. Then y is (aB+floor(U/g)) mod b; conditional on a, floor(U/g) is uniform on {0,...,B−1}. As the hidden coset element runs, the last output values are floor((y+bj)/D), with j uniform on 0,...,D−1. Their conditional mean is a constant plus G·floor(y/G)/D: the remainders mod D range uniformly over one coset of spacing G. In Cov(e_i,q_(i+t)) the constant drops out, as do all complete b-cycles of the floor(U/g) sum, leaving only B mod b entries. Once b divides B this sum is empty. Stationarity gives the length-k sum formula.

**Exact finite check.** The following tests 1,595 (b,d,t) triples against exhaustive word enumeration (double centers may be used to make every comparison rational).
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function shadow(b,d,h){
 let bt=1;const out=[];
 for(let t=0;t<=h;t++,bt*=b){
  const g=gcd(bt,d),D=d/g,B=bt/g,g1=gcd(b,D);
  if(B%b===0){out.push(0);break;}
  const ctr=(b-1)/2;
  let C=0;
  for(let a=0;a<b;a++){
   let z=0;for(let j=0;j<B%b;j++)z+=Math.floor(((a*B+j)%b)/g1);
   C+=(a-ctr)*z;
  }
  out.push(g1*C/(b*D*B));
 }
 return out;
}
function brute(b,d,t){
 let s=0,B=b**t, mid=(b-1)/2;
 for(let r=0;r<d;r++)for(let a=0;a<b;a++)for(let j=0;j<B;j++){
  const q=Math.floor((r*B*b+a*B+j)/d)%b;
  s+=(a-mid)*(q-mid);
 }
 return s/(d*b*B);
}
let cases=0;
for(let b=2;b<=12;b++)for(let d=2;d<=30;d++){
 const S=shadow(b,d,4);
 for(let t=0;t<=4;t++){if(Math.abs(brute(b,d,t)-(S[t]??0))>1e-10)throw Error([b,d,t]);cases++;}
}
console.log({cases,ex:[[6,2],[6,4],[10,12],[2,20],[6,18],[8,12],[12,18]].map(([b,d])=>[b,d,shadow(b,d,6)])});
```
