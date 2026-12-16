# The next catalogue coefficient distinguishes one spare from several

The [one-spare factorial law](https://github.com/eliottcassidy2000/math/blob/1e030195ca276bf3a97a1e8e92f66c9fe64df57f/research/gilbreath-one-spare-label-factorial-asymptotic.md) and the [uniform first correction](https://github.com/eliottcassidy2000/math/blob/0b89c0450b7093920bbe713620ff2010fb2f483a/research/gilbreath-deletion-catalogue-uniform-spares-and-second-order.md) leave the first coefficient independent of the number of spares. The next one detects whether there is exactly one spare, and an exact affine identity determines which later coefficient first detects each further spare.

Let α=1/e, A_d=a_(d+1) be the one-spare span, and D_(d,s) the exact span with s≥1 spare labels. Write C for the leading constant (approximately 3.2832369). Then uniformly in every integer s≥1,
```
D_(d,s)/(C d! d^(s−1−α))
 = 1 + b/d + [c − α(1−d^(1−s))]/d² + O(d^−3),
b = 1 − α(α+1)/2 = 0.7483926378...
c = 1.1744329091...
```
Thus the second coefficient is c with one spare and c−α=0.8065534679... with any larger number of spare labels, including s that grows with d.

## Second transfer coefficient

Use the notation h(z)=exp(z−∫₀^z b₀(t)dt) for the analytic factor in the original singularity analysis, where b₀(t)=(e^(−t)−α)/(1−t). Here b₀(1)=α and b₀'(1)=−α/2. Hence, setting u=1−z,
```
h(1−u)/h(1) = 1 − (1−α)u + [(1−α)²+α/2]u²/2 + O(u³).
```
Multiply by the known nonzero singular factor u^α. For a fixed β the first two coefficients in the gamma ratio Γ(n−β)/Γ(n+1), after extracting n^(−β−1), are β(β+1)/2 and β(β+1)(β+2)(3β+1)/24. Combining the three singular powers gives
```
B₁ = (α+1)(1−α/2)
B₂ = α(α+1)(α+2)(3α+1)/24
     + (1−α)(α+1)²(α+2)/2
     + [(1−α)²+α/2](α+1)(α+2)/2.
```
The original coefficient uses n=d+1; multiplying by (d+1)! and expanding in d gives b=B₁−α and c=B₂−(α+1)B₁+α(α+1)/2. Transfer is legitimate in the slit domain from the original differential equation; the local analytic part creates no inverse-power contribution at this singularity.

## Which relative depth first sees the next spare?

The affine fixed point is F_d=(d a_d−A_d)/(d−1). With R_d=a_d/A_d the expansion just found gives R_d=d^−1+α d^−2+O(d^−3), hence F_d/A_d=α d^−2+O(d^−3). The exact tail formula is
```
D_(d,s)/d^(s−1) = A_d − F_d(1−d^(1−s)).
```
The remainder is uniform because 0≤1−d^(1−s)<1. More strongly, the **difference between consecutive scaled spans** is exactly
```
D_(d,s)/d^(s−1) − D_(d,s+1)/d^s
 = F_d(1−1/d) d^(1−s).
```
Dividing by A_d gives α d^(−s−1)(1+O(1/d)), with the error independent of s. Thus after removing the obvious factor d per spare, the next spare first appears at relative order d^(−s−1). This is a statement about integer shift catalogues, not prime subsets or the left wall.

## Numerical replay

The recurrence is exact in BigInt; quadrature is only a check of C and convergence, not part of the proof.
```js
const OUT=console.log;
const alpha=1/Math.E, beta=1-alpha;
function I(t){let f=1,val=0;for(let k=1;k<=28;k++){f*=k;val+=(1-(1-t)**k)/(k*f);}return alpha*val;}
const h=t=>Math.exp(t-I(t));
function simpson(f,N){let S=f(0)+f(1);for(let i=1;i<N;i++)S+=(i%2?4:2)*f(i/N);return S/(3*N);}
const J=1+simpson(u=>{const t=1-u**(1/beta);return (Math.exp(2*t)+Math.exp(t))/(beta*h(t));},32768);
// gamma(1-alpha)=integral_0^infinity t^-alpha exp(-t) dt, remove its endpoint power.
const gamma=simpson(u=>{const t=50*u**(1/beta);return 50**beta/beta*Math.exp(-t);},32768);
const C=J*h(1)*alpha/gamma;
const a=[0n,1n,3n];let f=1n;
for(let i=2;i<=384;i++){
 let q=1n,S=0n;for(let j=0;j<=i-2;j++){
  S+=((i-j)%2?-1n:1n)*q*a[j];q=q*BigInt(i-j)/BigInt(j+1);
 }
 a.push(BigInt(i)*a[i]-S+1n);
}
const fac=[1n];for(let i=1;i<=384;i++)fac.push(BigInt(i)*fac.at(-1));
const quot=(a,b)=>Number(a*10n**22n/b)/1e22;
for(const d of [32,64,128,256,384]){
 const central=quot(a[d+1],fac[d])*d**alpha/C;
 const R=quot(a[d],a[d+1]);
 OUT({d,C,lead:d*(central-1),tail:d*d*((1-R)/(1-1/d)-1)});
}
```
