# The Pollock height obstruction survives proportional center separation

December 12, 2026. [The fixed-offset chart](https://github.com/eliottcassidy2000/each-problem/commit/465b83ecf73b8abf68a1a3f0bd2ea3b5157bc2a3) is locally surjective but has height-volume density below one quarter. Allowing a genuine proportional shift changes its leading volume but does not remove the obstruction.

Consider the five tetrahedral indices `D−a,D+a,E(D)−b,E(D)+b,F(D)`, with T_j=j(j+1)(j+2)/6, 0≤a<D, 0≤b<E(D), and exactly one prescribed E(D),F(D) for each integer D. Normalize D as the taller of the paired centers, so 1≤E(D)≤D. Assume E(D)/D→r∈[0,1] and F(D)/D→t≥0, finite. The indices are positive integers; floor schedules and bounded offsets are allowed.

**Theorem.** The represented positive integers have upper density at most
```
C(r,t)=integral_[0,1]² r/(1+3x²+r³(1+3y²)+t³/2) dx dy.
```
Uniformly C(r,t)<0.300. If the singleton stays at least as high as the taller center in the limit (t≥1), then uniformly C(r,t)<0.250. Thus three fixed-limit proportional schedules cannot cover all integers, and even four cannot if their singleton ratios are at least one. These are pairing-chart obstructions, not a disproof of [Pollock's five-tetrahedral conjecture](https://vadim.sdsu.edu/maa-pollock-v3.pdf). The volume constant genuinely increases when the singleton can be small: C(19/25,0)>0.296. This last statement counts charts, not distinct represented values.

## Scale and count

The leading form is
```
N = (D³+E³)/3+F³/6 + D a²+ E b² + O(D²)
```
for fixed finite limit ratios (or replace the O(D²) by o(D³) after substituting the limits). For instance the exact centered pair T_(D−a)+T_(D+a)=2T_D+(D+1)a². The count under a height bound X forces D=O(X^(1/3)). Scaling the three summation coordinates (D,a,b) gives a limiting Riemann-integrable cubic region. For D≥δX^(1/3), the ratio hypotheses are uniform; for D below this cutoff each center has at most D² radius pairs, so the omitted region costs O(δ³X) triples. This also treats r=0 as zero leading volume. Multiple triples may give the same value.

Put a=Dx and b=rDy in the scaled region. The Jacobian factor in the radii is rD². The upper integration limit on D is the inverse cube root of `(1+r³)/3+t³/6+x²+r³y²`. Integrating D² gives the displayed formula. At r=t=1 it agrees with Euler's fixed-offset constant. The dependence on t is monotone, so only t=0 and t=1 need to be bounded.

## Rigorous uniform certificate over r, not just a grid plot

For either t=0 or t=1 write the integrand as f=r/(A+Br³), where A=1+3x²+t³/2 and B=1+3y². The absolute second x and y derivatives are at most 78: differentiating the reciprocal bounds their two terms by 6 and 72, as denominators are at least one and r≤1. Thus product midpoint quadrature at N points per dimension has error at most 156/(24N²)=13/(2N²).

Also f_r=(A−2Br³)/(A+Br³)². Differentiating and using |A−2Br³|≤2(A+Br³), B≤4 gives |f_rr|≤72. The error in linear interpolation of the integral across each interval of the r mesh of spacing 1/R is at most 72/(8R²)=9/R². The exact integer sums below certify that midpoint values on the R=64,N=128 mesh are below 0.297 for t=0 and below 0.247 for t=1. In either case adding 13/(2·128²)+9/64² costs less than 0.003. A separate exact lower sum, subtracting the same quadrature bound with N=256, gives C(19/25,0)>0.296.

```js
function verify(){
function mid(N,R,J,S,singleton){
 N=BigInt(N); R=BigInt(R); J=BigInt(J); S=BigInt(S);
 const A=Array.from({length:Number(N)},(_,i)=>4n*N*N+3n*(2n*BigInt(i)+1n)**2n);
 const num=4n*N*N*J*R*R*S;
 let hi=0n,lo=0n;
 const extra=singleton?2n*N*N*R**3n:0n;
 for(const x of A){const b=R**3n*x+extra;for(const y of A){
  const den=b+J**3n*y;
  hi+=(num+den-1n)/den;lo+=num/den;
 }}
 return [lo,hi,S,N];
}
for(let j=0;j<=64;j++){
 for(const [flag,cap] of [[false,297n],[true,247n]]){
  const [_,u,S,N]=mid(128,64,j,10000000,flag);
  if(1000n*u>=cap*S*N*N)throw Error("upper certificate "+j+" "+flag);
 }
}
const [lo,_,S,N]=mid(256,25,19,10000000,false);
if(1000n*(2n*lo-13n*S)<=296n*2n*S*N*N)throw Error("lower certificate");
return true;
}
console.log(verify());
```

The largest paired center is the density coordinate; the proportions are prescribed before testing targets. A target-dependent or nonconvergent schedule is not covered by this theorem. A finite menu of such proportional-limit charts can combine several local congruence mechanisms, but three of them still cannot pay the global height count.

## Why the index center matters

[Kaczynski's smaller-center chart](https://github.com/eliottcassidy2000/math/commit/1f9b61183fa05da16aaa79e6073165705e131287) fixes one pair for each shorter center. Here the taller center is the free index, so a shorter center may repeat. The two height volumes need not optimize in the same place. At t=0, setting A=1+3x², B=1+3y², the r derivative at r=1 is the integral of (A−2B)/(A+B)². By symmetry this is −(1/2) times the integral of 1/(A+B), strictly negative. Moving r below one therefore improves the taller-index volume relative to equal centers, compatibly with the smaller-index obstruction.
