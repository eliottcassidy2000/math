# The first complex renewal pole gives the next rail-bias term

**PROVED for fresh uniform folds.** Refine [the parity-dependent quartic estimate](https://github.com/eliottcassidy2000/math/commit/e4ec9276436864bc213d97b5a733cc0eca694cf7) and [Lovelace's improved strip](https://github.com/eliottcassidy2000/math/commit/047a6dd7fa6c37ea126b5088333d1df78f22b1a5). Put A=1/(4 log 2−2), a=log 2. There are an explicitly defined complex number s_* and coefficient C_* such that
```
p_m = A/m² + A((-1)^m−1/8)/m⁴ + 2 Re(C_* m^(s_*−2)) + O(m^−5).
```
The pole location is about −2.54536493+10.75397518i. Numerical evaluation suggests C_*≈−0.53093−1.50167i; this decimal and nonvanishing of C_* are not certified. The exact coefficient formula and remainder do not require nonvanishing.

## Locate the only two nonzero poles across the wider strip

The kernel transform is K(s)=(2e^(−as)−1)/(1−s), with the removable value at s=1. For s=−u+iy, y>0, K(s)=1 implies
```
z=2+u, M=2e^(au), z=M cos(ay), y=M sin(ay).
```
Up to u=25/8, ay≤aM<4π. Positivity of cosine and sine leaves the initial quadrant or the quadrant just above 2π. The initial quadrant is impossible by tan(ay)>ay>y/z. In the second quadrant in this list (2π,2π+π/2), set Y(u)=sqrt(M²−z²). The equation reduces to
```
G(u)=Y(u)−(2π+acos(z/M))/a=0.
```
Here Y(u)>0 for u>0. Differentiation gives
```
G'(u)=(aM²−2z+1/a)/Y = a[(z−1/a)²+Y²]/Y > 0.
```
At u=0 the continuous value is −2π/a; Lovelace's exclusion through u=5/2 gives a negative value there. At u=3, Y=sqrt(231)>15 while the phase term is less than 5π/(2a)<12. This gives exactly one u_*∈(5/2,3), hence exactly two conjugate poles. They are simple because 1−a(2−s_*) has nonzero imaginary part. The real line and right half-plane have no other kernel roots (the apparent s=1 of the cleared equation is removable and is not a root).

## Residue and finite boundary evaluation

Put H_m=m²p_m−A−A((-1)^m−1/8)/m² and h(t)=H_floor(exp t) for t≥0, zero below. The existing discrete-to-continuous comparison proves R=h−k*h=O(e^−3t), k(t)=e^t on [0,a]. Move the inverse contour of K²/(1−K) to −25/8; its O(|Im s|^−2) decay makes the shift valid. Keep the residue at zero and the two conjugate residues −1/K'(s_*). Convolve with R. The constant vanishes since h→0; each conjugate term contributes its full transform of R up to O(e^−3t); all other terms are O(e^−3t) by the wider strip and decay of R. This gives the stated expansion with
```
C_* = −(1/K'(s_*)) ∫_0^∞ e^(−s_* t) R(t) dt.
```

The coefficient can be estimated without simulating the whole residual. At N≥2, Fubini and K(s_*)=1 cancel the integral over t<log(N/2), giving the following finite-window approximant:
```
C_*(N)= −1/[1−a(2−s_*)] ·
 ∫_(N/2)^N H_floor(x) [(2−s_*)x^(−s_*−1)−N^(1−s_*)x^−2] dx .
```
Indeed in the truncated residual integral the uncanceled kernel factor is ∫_(log(N/x))^a e^((1−s_*)y)dy. Substitute x=e^t, use 2^(1−s_*)=2−s_*, and K'(s_*)=[1−a(2−s_*)]/(1−s_*). The difference C_*−C_*(N) is O(N^(−(3+Re s_*))) from the residual tail. This is a boundary-window formula with a convergent error order, not a fitted decay rate. Each integral on a unit bin is elementary. The diagnostic below uses midpoint quadrature and a fixed-point recurrence; it illustrates the coefficient but does not certify a numerical enclosure.
```js
const a=Math.log(2);
let lo=2.5,hi=3;
const g=u=>{let B=2*Math.exp(a*u),z=2+u,Y=Math.sqrt(B*B-z*z);return [Y-(2*Math.PI+Math.acos(z/B))/a,Y];};
for(let i=0;i<55;i++){const u=(lo+hi)/2;if(g(u)[0]<0)lo=u;else hi=u;}
const u=(lo+hi)/2,y=g(u)[1],S=10n**65n;
let log=0n, pow=3n;for(let j=0;j<80;j++,pow*=9n)log+=2n*S/(pow*BigInt(2*j+1));
const A=S*S/(4n*log-2n*S),p=[0n,S],P=[0n,S],e=[0,0];
for(let m=2;m<262144;m++){
 const j=m>>1,M=BigInt(m);
 p[m]=(2n*(P[m-1]-P[j])+(m%2?0n:p[j]))/(2n*M-1n);
 P[m]=P[m-1]+p[m];
 e[m]=Number(M*M*p[m]-A-A*BigInt(m%2?-9:7)/(8n*M*M))/Number(S);
}
const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
const polar=(a,b)=>[a*Math.cos(b),a*Math.sin(b)];
for(const N of [16384,65536,262144]){
 let re=0,im=0;
 for(let j=N/2;j<N;j++){
  const x=j+0.5,L=Math.log(x),M=Math.log(N);
  const w=mul([2+u,-y],polar(Math.exp((u-1)*L),-y*L));
  const z=polar(Math.exp((1+u)*M-2*L),-y*M);
  re+=e[j]*(w[0]-z[0]);im+=e[j]*(w[1]-z[1]);
 }
 const c=1-a*(2+u),d=a*y;
 console.log(N, ...mul([-re,-im],[c/(c*c+d*d),-d/(c*c+d*d)]));
}
```
This is an iid fold-clock result and does not assume anything about primes.
