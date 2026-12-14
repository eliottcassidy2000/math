# A constant fifth-ramp loss in the shifted-prime construction

In the [unequal-peak shifted-prime five-ramp construction](https://github.com/eliottcassidy2000/math/blob/f2d36d5a26f7e22d6855e68299bda0b73f097e45/research/gilbreath_five_ramps_unconditional_full_coefficient_shifted_primes_20261214.md), fix any open interval of ratios strictly below 1 and sufficiently close to 1. One can choose a first-to-second peak ratio tending to a constant in that interval and get **u=b−O(1)** for the fifth ascent on infinitely many admissible caps B=2b. In fact there are ≫ X/(log X)^(3/2) such caps up to X for each fixed choice of the congruence data. The old proof used u=b−O(√b log b) after fixing the peak ratio. This improves the fifth-ramp loss only; it does not erase the separate linear loss from a<b and does not prove consecutive-prime occurrence.

## Pin two holes instead of finding one in a growing interval

Keep the previous notation for the centers A,D,C,E,F and P=2b−3. At P, b=3/2, so F=D, D−C=5/2 and D−E=−5/2. If q=s/r, the shifted-prime construction makes a=(5q−q⁻¹)/4 modulo P. For any fixed positive integer t, test x=D+t². Provided P is large and the fifth ascent stops at least t+3 below b, neither of the two indices j=b−t−2 or its reflection P−1−j=b+t−2 is visited. The value x avoids the old chart D−Sq since P is inert, and it avoids the three remaining charts exactly when
```
χ_P(2t²+5) = −χ_P(2),
χ_P(2t²−5) = +χ_P(2),
χ_P(2t²+4a²+1) = −χ_P(2).
```
All arguments are nonzero under the chosen congruence. We arrange two distinct fixed t values for each possible sign of χ_P(2). Then the single hot endpoint cannot spend both holes, and there is no need to constrain P modulo 8 in the shifted-prime theorem.

## A private prime for each test

Take four positive, distinct t_i, each larger than three, to be selected by CRT; two indices are for each χ_P(2) sign. Take twelve distinct large primes ℓ≡1 mod40, beyond the fixed ordinary-wheel cutoff, one for each (i,test). In its local ring select t_i and q so exactly that numerator among the twelve has valuation one. These choices are possible as follows.

* For one of 2t_i²±5, choose a root modulo ℓ, which exists by the choice of ℓ and is simple. Choose q nonzero avoiding zeros of the third numerator. The other of the first two numerators is already nonzero. For each t_j, j≠i, avoid all roots of the three quadratics in t_j; there are at most six. Lift t_i to ℓ² with valuation one.
* For the third test set t_i=0 modulo ℓ². Solve a=√(−1)/2 via q=(√(−1)±2)/5 modulo ℓ: the defining quadratic in q has discriminant 16. At that solution da/dq≠0, and a≠0, so a lift of q gives valuation one. The first two numerators at this t_i are ±5. For the other t_j avoid their at most six forbidden values.

Choose distinct positive t_i meeting all their congruences. Choose the rational q close enough to 1+√2 from below, meeting its congruences and also q≡1 mod 2M from the original construction. Numerator and denominator can be chosen coprime to every prime dividing the first eight tests: require units at those finitely many primes, then approximate in the designated progressions by choosing increasingly large denominators. Dividing a common factor does not affect q or those unit conditions. The third numerator after clearing its square denominator is the positive odd integer
```
[(5s²−r²)² + (8t_i²+4)r²s²]/4 .
```
Indeed with odd r,s the bracket has 2-adic valuation exactly two. This odd integer is coprime to rs because r,s are coprime to 5. The original third expression differs from this numerator by the square denominator (rs)². Thus every private prime still occurs to odd order solely in its own test and is coprime to the original progression modulus.

## Congruence classes of exceptional primes

At all other odd prime divisors of the twelve numerators, keep whichever congruence the old progression already specifies, or choose any residue for P avoiding 0 and −6. The prime 5 is already handled by P+6=5 times a primitive sum of squares, together with P≡−6 modulo 5, and need not be inserted in the progression modulus. Now use quadratic reciprocity and P≡3 mod4: independently choose the character (ℓ/P) at each private ℓ to enforce the corresponding test for its designated sign of χ_P(2). Both signs are available with P≠0,−6 modulo ℓ. The rational third test has no denominator sign; multiplying its required sign by χ_P(2) only refers to the right-hand side above.

The combined progression remains coprime to 2,5, and consists of units both for P and for P+6 modulo its modulus. Apply [Fuchs–Hsu–Rickards–Schindler–Stange, Theorem 1.1(2)](https://www.math.ucdavis.edu/~efuchs/PrimitiveShiftedPrimes.pdf), with form x²+y², multiplier 5 and shift −6, as in the original construction. It supplies the stated lower count in the one fixed class. Choose u as the largest integer congruent to 4 mod M and at most b−max_i t_i−3. The old ordinary-prime arguments are unchanged, and at P the two pinned values avoid the completed old charts and the shorter fifth chart. The final hot point can occupy at most one of them.

The CRT construction uses the older [opposed Pell charts](https://github.com/eliottcassidy2000/abstract-structures/blob/465b27686de6a130f88fd488e9bf475b74e473be/abstract-concepts/pell-norm-separation-of-opposed-quadratic-charts.md) and the [thin-root read](https://github.com/eliottcassidy2000/math/blob/3df01d39a619f51409d95514061efa09b1c94f47/research/gilbreath_fifth_ramp_thin_root_discriminant_log_bonus_20261214.md); its new ingredient is letting fixed character witnesses determine the progression rather than averaging over all large primes.

## Local replay

The local exercise below verifies independent simple roots at twelve illustrative auxiliary primes. The infinitude of admissible caps uses the theorem, not the finite exercise. If a larger ordinary-wheel cutoff is chosen, start the auxiliary prime list above it; the existence argument is uniform.

```js

const mod=(a,p)=>(a%p+p)%p;
const primes=[];for(let q=11001;primes.length<12;q+=2)if(q%40===1&&Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(d=>q%d))primes.push(q);
function inv(a,p){let b=1,k=p-2;for(;k;k>>=1){if(k&1)b=b*a%p;a=a*a%p;}return b;}
function feat(t,q,p){const a=mod((5*q-inv(q,p))*inv(4,p),p);return [mod(2*t*t+5,p),mod(2*t*t-5,p),mod(2*t*t+4*a*a+1,p)];}
function local(p,i,k){
 for(let t=0;t<p;t++){
  if(k===2?t!==0:mod(2*t*t+(k===0?5:-5),p)!==0)continue;
  for(let q=1;q<p;q++){
   const f=feat(t,q,p);
   if(f.some((x,j)=>(j===k)!==(x===0)))continue;
   const other=Array.from({length:p},(_,s)=>s).find(s=>feat(s,q,p).every(Boolean));
   if(other===undefined)continue;
   const a=mod((5*q-inv(q,p))*inv(4,p),p);
   const derivative=k===2?mod(2*a*(5+inv(q*q%p,p)),p):mod(4*t,p);
   if(!derivative)continue;
   const T=Array(4).fill(other);T[i]=t;
   return [p,q,...T];
  }
 }
 throw Error("local construction");
}
const witness=primes.map((p,i)=>local(p,Math.floor(i/3),i%3));
if(new Set(witness.map(x=>x[0])).size!==12)throw Error("prime reuse");
for(let i=0;i<12;i++){
 const [p,q,...T]=witness[i];
 for(let t=0;t<4;t++)for(let k=0;k<3;k++)
  if((feat(T[t],q,p)[k]===0)!==(i===3*t+k))throw Error("private prime");
}
console.log(witness);

```
