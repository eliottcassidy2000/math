# A certified continuous lower bound within 0.000245 of the three-line clock

For the named spectrum {0,δ,2δ}, let T* be the smallest scaled horizon δN of a positive correlated clock canceling all 18 nonzero characters. The exact certified bracket is
```
(25429/10000) pi < T* ≤ 7.989.
```
The lower endpoint is about 7.98875596. The upper endpoint is the [13-address continuous construction](https://github.com/eliottcassidy2000/math/blob/3728dc44f3a03f5b80b6eb97c061ae659b6090cc/research/riemann-artin-two-harmonic-continuous-eight-clock.md), not a new claim here. The lower certificate applies to **all continuous positive clocks**, not just clocks on the grid used to certify it. No exact characterization of the extremal measure is asserted.

## The separating functional

Fix T=(25429/10000)π. Symmetrize the three nonnegative port phases a,b,c with a+b+c=T. This preserves exact cancellation: permuting ports only permutes the original frequency triple and changes an irrelevant global phase. An exact clock must then have expected moments zero for the five-vector consisting of averages of cos a, sin a, cos 2a, sin 2a over its three phases, followed by the average of cos(a−b), cos(b−c), cos(c−a). These are the two marginal harmonics and the real directed difference; odd parts of directed differences cancel by symmetry. Thus it is enough to exhibit a strictly negative combination of these five functions on the entire simplex.

The coefficients are (51144522,−146675670,−66905510,−62946013,100000000)/10^8. On the grid a,b,c equal integer multiples of h=T/8192, the maximum of the functional, verified below using big integers, is less than −10^−5. Use local simplices of the same grid: any phase allocation is a convex combination of rounded allocations with **each** coordinate changing by at most h. To see this, take the three floors of the scaled phases; the sum of residuals is an integer 0,1,2. For 1 use the three unit vectors as the rounding choices, and for 2 use their complements. The convex weights reproduce the original fractions.

In Taylor's theorem the linear changes cancel after averaging. Each marginal cos/sin of the first harmonic contributes remainder at most h²/2, and for the second harmonic at most 4h²/2. Each difference changes by at most 2h and gives remainder at most 4h²/2. The coefficient-weighted curvature bound is therefore <12, and the grid-to-continuum error is <6h²<6/1024²<10^−5. This keeps the functional strictly negative everywhere. Consequently exact cancellation is impossible at T; it is impossible at shorter horizons as well because feasible laws extend to larger horizons by adding to the slack port. The strict separation persists in a small neighborhood of T by continuity.

## Exact integer replay of the separator

The code uses the truncated decimal for pi with error <10^−39, verifiable from Machin's formula with 32 terms at 1/5 and 12 at 1/239. Reduce every argument to [−pi,pi] using the exact rational multiple before the Taylor evaluation. Truncate after degree 44. The Taylor remainder is at most (22/7)^45/45!, and there are at most 45 independent truncations of size 10^−22; together with the pi enclosure each trigonometric error is <10^−20. The last comparison deliberately leaves more than 10^−6 of slack before adding the grid interpolation allowance.
```js
const n=8192,Q=10n**22n,P=3141592653589793238462643383279502884197n,R=10n**39n;
const D=10000n*BigInt(n),W=[51144522n,-146675670n,-66905510n,-62946013n,100000000n];
const fac=[1n];for(let i=1;i<=44;i++)fac.push(fac.at(-1)*BigInt(i));
function trig(k){
 let d=BigInt(k)*25429n%(2n*D);if(d>D)d-=2n*D;
 const a=d*P,b=D*R;let cc=0n,ss=0n,p=1n,q=1n;
 for(let j=0;j<=44;j++){
  const v=Q*p/(q*fac[j]);
  if(j&1)ss+=(j%4===1?v:-v);else cc+=(j%4===0?v:-v);
  p*=a;q*=b;
 }
 return [cc,ss];
}
const C=Array.from({length:2*n+1},(_,i)=>trig(i));
const F=Array.from({length:n+1},(_,i)=>
 W[0]*C[i][0]+W[1]*C[i][1]+W[2]*C[2*i][0]+W[3]*C[2*i][1]);
let max=null,count=0;
for(let a=0;a<=n/3;a++)for(let b=a;b<=(n-a)/2;b++){
 const c=n-a-b;
 const v=F[a]+F[b]+F[c]+W[4]*(C[b-a][0]+C[c-b][0]+C[c-a][0]);
 if(max===null||v>max)max=v;
 count++;
}
if(count!==5596502||max!==-33171430878986510131796396n)throw Error("grid certificate");
if(max>=-3310n*Q)throw Error("margin");
```
The values of v are scaled by 3·10^8·Q, so the final comparison implies a true grid upper bound below −10^−5 even after the trigonometric errors. Only sorted triples are checked, since the separating functional is fully symmetric. The proof concerns finite named-spectrum orthogonality, not location of Artin zeros or arithmetic descent.
