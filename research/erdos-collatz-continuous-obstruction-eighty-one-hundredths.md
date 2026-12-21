# Exact halving on a dyadic grid pushes the continuous Collatz obstruction past 0.8

**Proved by an exact finite integer certificate.** For every 0<b≤81/100 and every λ>0, the actual continuous joint envelope has survival mass Ω(0.965937^t), which is strictly slower than the multiplier rate ρ≈0.965906553. Combined with [the 21/20 upper certificate](collatz-exact-envelope-intercept-twenty-one-twentieths.md) and [openness of the slower-rate set](gauss-collatz-continuous-intercept-obstruction-thirty-three-sixty-fourths.md), this independently places the critical intercept in (81/100,21/20]. [Hadamard's later, finer computation](hadamard-collatz-continuous-obstruction-through-845-over-1024.md) gives the stronger intercept lower bound 845/1024. It is not a result on the eventual orbit of an individual positive integer.

The difference from [fixed absolute mesh](euclid-collatz-continuous-intercept-half-grid-obstruction.md) is to preserve *halving exactly* across scales. The mesh keeps 2,500 equal mantissa slots per octave for 32 octaves and rounds only the odd step. This extends [Shannon's three-quarter dyadic certificate](shannon-collatz-continuous-exponent-lower-intercept-three-quarters.md) to a finer, explicitly specified register. The even arrow changes the octave, not the slot, as in the [marked Collatz table construction](erdos-marked-three-five-paley-torus-petersen-topologies.md).

## Safe rounding and the integer acceptance test

The exact second coordinate is x=bA+B. Its two maps are E(x)=x/2 and O(x)=(3x+1)/2. Start at x=b. Both bits of the prefix OO preserve x>b, and its endpoint exceeds 5/4 for b>0. Thus the true state after that prefix is strictly above the grid minimum g₀=81/100.

A live register value is always a strict lower bound on the true state, so its equality to g₀ is safe. If it halves below g₀, kill the register. Otherwise the even update is exact. The odd update rounds down to the largest grid point at or below the image, with the largest grid point used as a cap. Both maps are increasing and every live value is ≥g₀≥b. Hence every live grid path gives a surviving word of the actual joint envelope, even at b=g₀.

Let A be the register's two-successor matrix, with killed children contributing zero. The code uses ordinary numerical iteration only to *propose* positive integer weights v; acceptance checks the exact inequality 1,000,000 A v ≥ 2·965,937 v at every state with BigInt integers. Positivity then gives A^t 1 ≥ (2·0.965937)^t v/max(v); divide by 2^t and include the fixed prefix. The rate is strictly greater than ρ because even the test exponent q=1/2 gives ρ≤(1+√3)/(2√2)<0.965937. This last inequality follows by squaring twice with positive sides.

## An analytic small-intercept limit from the guarded binary language

There is also a non-grid quantitative bound near b=0. Put m=floor(log₂(3+1/b))≥2. After a fixed leading odd bit, allow any run of at most m−1 evens between odd bits. Starting above b, every block O E^j with 0≤j≤m−1 stays above b: at the largest j its endpoint at the *boundary* is (3b+1)/2^m≥b, and strict survival follows for any start above the boundary. The pieces parse uniquely by their odd markers, the same guarded-language device as [the raw Collatz parity cylinders](collatz-operator-ring-zeckendorf-cylinders-exact-moment-recurrence.md) but now used on the continuous affine process.

Let r_m be the unique root in (1/2,1) of Σ_(j=1)^m (2r_m)^(-j)=1. The recurrence on uniquely parsed words (or induction using its positive coefficients) bounds fair survival below by a constant times r_m^t. The geometric sum gives 1−r_m=(2r_m)^(-m)/2. In particular 1−r_m=2^(-m−1)(1+O(m 2^(-m))) as m→∞: evaluating the sum at 1−2^(-m) first bounds 1−r_m by 2^(-m) for all sufficiently large m, then expand r_m^(-m). Because 2^m>(3+1/b)/2, the exact continuous rate R(b) obeys 1−R(b)≤b+O(b² log(1/b)) as b→0. On the rung b=1/(2^m−3), the guaranteed gap 1−r_m is (1/2+o(1))b. This is a one-sided error-rate estimate; it does not imply that the linear coefficient for the true process is 1 or 1/2.

## Replay

```js
const R=2500,K=32,p=81,q=100,D=q*R,g=[];
for(let k=0;k<K;k++)for(let j=0;j<R;j++) g.push((R+j)*p*2**k);
const n=g.length;
if(n!==80000||!Number.isSafeInteger(3*g.at(-1)+D)) throw Error('grid');
const E=Int32Array.from(g,(_,i)=>i-R),O=Int32Array.from(g,x=>{let z=3*x+D,l=0,h=n;while(h-l>1){let m=(l+h)>>1;if(2*g[m]<=z)l=m;else h=m;}return l});
let a=new Float64Array(n).fill(1),b=a.slice();
for(let j=0;j<1900;j++){
 for(let i=0;i<n;i++)b[i]=(E[i]<0?0:a[E[i]])+a[O[i]];
 let s=b[n-1];for(let i=0;i<n;i++)b[i]/=s;
 [a,b]=[b,a];
}
let v=Array.from(a,x=>BigInt(Math.round(x*1e10))),min=10n**12n;
for(let i=0;i<n;i++){
 let z=(E[i]<0?0n:v[E[i]])+v[O[i]];
 if(v[i]<=0n||1000000n*z<2n*965937n*v[i])throw Error(i);
 let a=(z*10n**12n)/(2n*v[i]);if(a<min)min=a;
}
if(min<965937000000n)throw Error('lower bound');
console.log({n,min:String(min),first:String(v[0])});
```

## Refined transition bound: 425/512

The independent 81/100 certificate above preserves halving in octaves based at 81/100. Moving the octave seam to the powers of two and extending the cap allows a stronger check with *fewer* states. With 41,133 states starting immediately above 425/512, the smallest integer slack is 19,455,664 for the rate 0.965939. This is above ρ(1/2), so no high-precision bound on the minimizing exponent is needed. It improves the 845/1024 lower intercept and, with [the upper verification at 101/100](lagrange-collatz-continuous-intercept-101-over-100.md), gives the bracket (425/512,101/100]. The implementation below retains [Cauchy's grid and exact verification method](cauchy-collatz-continuous-intercept-thirteen-sixteenths-dyadic-obstruction.md) and changes the boundary and parameters.

```js
function grid(B,D,J,rounds){
 const X=[];for(let i=B+1;i<D;i++)X.push(i);
 for(let j=0;j<J;j++){const d=2**j;for(let i=D;i<2*D;i++)if(i*d>B)X.push(i*d);}
 if(3*X.at(-1)+D>Number.MAX_SAFE_INTEGER)throw Error('integer range');
 const n=X.length, floor=y=>{let a=0,b=n;while(a<b){let m=(a+b)>>1;if(X[m]<=y)a=m+1;else b=m;}return a-1;};
 const e=Int32Array.from(X,x=>floor(Math.floor(x/2))),o=Int32Array.from(X,x=>floor(Math.floor((3*x+D)/2)));const start=floor(Math.floor((3*B+D)/2));
 let v=new Float64Array(n).fill(1),w=new Float64Array(n),rate=1;
 for(let j=0;j<rounds;j++){
  let hi=0;
  for(let i=0;i<n;i++){let z=(e[i]<0?0:v[e[i]])+v[o[i]];w[i]=z;if(z>hi)hi=z;}
  for(let i=0;i<n;i++)v[i]=w[i]/hi;rate=hi;
 }
 let low=Infinity,min=1;for(let i=0;i<n;i++){
   let z=(e[i]<0?0:v[e[i]])+v[o[i]];if(v[i]>0)low=Math.min(low,z/v[i]);min=Math.min(min,v[i]);
 }
 return {B,D,J,n,low,rate,min,v0:v[start],start,e,o,v};
}

const d=grid(850,1024,40,4500), w=Array.from(d.v,x=>BigInt(Math.floor(x*1e12)));
let min=null;
for(let i=0;i<w.length;i++){
 if(w[i]<=0n)throw Error('positivity');
 const z=1000000n*((d.e[i]<0?0n:w[d.e[i]])+w[d.o[i]])-2n*965939n*w[i];
 if(z<0n)throw Error('integer inequality '+i);
 if(min===null||z<min)min=z;
}
if(d.n!==41133||w[d.start]<=0n||min!==19455664n)throw Error('grid check');
```
