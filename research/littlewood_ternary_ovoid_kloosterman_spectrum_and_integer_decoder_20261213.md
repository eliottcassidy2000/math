# Ternary ovoid scalar read: Kloosterman spectrum and an integer decoder

The [ternary ovoid elliptic covariance](https://github.com/eliottcassidy2000/math/blob/11c54c76a3858c580c0381de59f26898124fbb7b/research/ternary-ovoid-scalar-flags-elliptic-correlation.md) has a global Fourier interpretation. For Q=3^m and any nonsquare ν in F_Q, the square/nonsquare readouts of all vertical increments form an **invertible** Q-by-Q bank (A), with entries
```
A(c,t) = f(t−c),     f(t)=χ(t²−ν).
```
Here χ is the quadratic character, valued in the integers; its values on this bank are always ±1 because ν is a nonsquare. In contrast, the zero/nonzero flag bank is constant. The centered covariance has rank Q−1, and the integral cokernel of the uncentered bank has two copies of one cyclic factor for each nonsquare parameter.

## Spectrum from the conic

For ψ(t)=exp(2πi Tr(t)/3), use the unaugmented Kloosterman sum
```
K(a) = Σ_(u≠0) ψ(u+a/u).
```
The ordinary convention in some [work on ternary Kloosterman congruences](https://arxiv.org/abs/1006.1802) includes the zero term; that convention is K(a)+1. The sum of f is −1 by the elementary split conic parametrization (t−v)(t+v)=ν. For a nonzero translation frequency λ,
```
Σ_t f(t) ψ(λt)
 = Σ_(u≠0) ψ(λ(u+ν/u)/2)
 = K(νλ²/4).
```
The first equality counts the solutions of v²=t²−ν with their additive weights, subtracting the zero Fourier sum of the constant word. The second changes variables to λu/2. As λ ranges over the nonzero field elements, each nonsquare parameter occurs twice.

Pairing u with −u shows the trace counts for 1 and 2 agree, so K(a) is the integer (N_0−N_1=Q−1−3N_1), which is −1 modulo 3 and never zero. On this nonsquare subfamily the integer is also even: f is ±1, so each sum of f over a fixed trace class of λt is odd, and its Fourier coefficient is the difference of the trace-zero sum and either of the two equal other sums. Thus every nonconstant singular value of A is at least 2. Its centered covariance has nontrivial eigenvalues K(a)²/Q, each indexed by the two corresponding frequencies, and a single zero eigenvalue for the constant mode. Plancherel also gives the exact restricted second moment Σ_(a nonsquare) K(a)²=(Q²−1)/2.

## Integral and trit recovery

The determinant is (-prod_{atext{ nonsquare}} K(a)^2). In fact,
```
coker_Z(A) ≅ ⊕_(a nonsquare) (Z/|K(a)|Z)².
```
For any prime ℓ≠3, adjoin a primitive cube root of unity to Z_ℓ if necessary, an unramified extension. The additive Fourier matrix and its inverse are integral and invertible there (Q is a unit), so the ℓ-adic Smith valuations are precisely those of the integer eigenvalues above. Passing to an unramified coefficient extension does not change Smith valuations. There is no 3-primary component by the determinant congruence; combining the prime-primary descriptions gives the asserted group, without claiming those cyclic factors are already in divisibility order.

There is an elementary explicit inverse modulo 3. Every additive translation operator has cube the identity, they commute, and cubing in characteristic three adds their cubes. Thus the convolution operator satisfies (A^3=(Σ f)^3 I=-I), and (A^{-1}=-A^2) over F₃. In other words the same bank, applied twice and negated, recovers an arbitrary trit vector from its scalar-character measurements. If the observer instead records the single bit for “square” and uses the bank (B=(A+J)/2) with J the all-ones matrix, then (B^3=I) over F₃ and (B^{-1}=B^2); the coefficients of its convolution sum to ((Q−1)/2equiv1). This is information in the square/nonsquare pattern, not in the constant zero flags.

For Q=3 the nonconstant spectrum is 2,2, agreeing with the elliptic covariance (-1/2) after normalizing the correlation between distinct translates. The exact checks at Q=9 and 27 give:
```
Q=9:   2 (4 times), −4 (4 times)
Q=27:  2 (12 times), −4 (6 times), 8 (6 times), −10 (twice).
```
This is a spectral and arithmetic recovery statement at one fixed nonzero horizontal direction. It does not require an absolute shtuka or say all directions' observables are jointly independent.

## Exact finite replay

```js
const mod=x=>(x%3+3)%3;
function field(poly){
 const m=poly.length,q=3**m,p=Array.from({length:m},(_,i)=>3**i), dig=x=>p.map(a=>Math.floor(x/a)%3);
 const enc=a=>a.reduce((s,x,i)=>s+mod(x)*p[i],0);
 const add=(a,b)=>enc(dig(a).map((x,i)=>x+dig(b)[i]));
 const neg=a=>enc(dig(a).map(x=>-x)), sub=(a,b)=>add(a,neg(b));
 const mul=(x,y)=>{const u=dig(x),v=dig(y),r=Array(2*m-1).fill(0);
  for(let i=0;i<m;i++)for(let j=0;j<m;j++)r[i+j]+=u[i]*v[j];
  for(let k=2*m-2;k>=m;k--)for(let j=0;j<m;j++)r[k-m+j]-=r[k]*poly[j];
  return enc(r.slice(0,m));};
 const pow=(x,n)=>{let s=1;while(n){if(n%2)s=mul(s,x);n>>=1;x=mul(x,x);}return s;};
 const tr=x=>{let z=0;for(let j=0;j<m;j++){z=add(z,x);x=pow(x,3);}if(z>2)throw Error("trace");return z;};
 const chi=x=>x===0?0:(pow(x,(q-1)/2)===1?1:-1);
 return {q,add,neg,sub,mul,pow,tr,chi};
}
for(const p of [[0],[1,0],[2,2,0]]) {
 const {q,add,neg,sub,mul,pow,tr,chi}=field(p);
 const nu=Array.from({length:q-1},(_,i)=>i+1).find(u=>chi(u)===-1), xs=Array.from({length:q},(_,i)=>i);
 const f=xs.map(x=>chi(sub(mul(x,x),nu)));
 if(f.reduce((s,x)=>s+x,0)!==-1||f.some(x=>x===0))throw Error("f");
 const conv=(f,g)=>xs.map(x=>xs.reduce((s,y)=>mod(s+f[y]*g[sub(x,y)]),0));
 if(conv(f,conv(f,f)).some((v,x)=>v!==(x===0?2:0)))throw Error("cube");
 const freq={};
 for(const l of xs.slice(1)){
  const vals=[0,0,0];for(let x=0;x<q;x++) vals[tr(mul(l,x))]+=f[x];if(vals[1]!==vals[2])throw Error("nonreal Fourier");
  const a=mul(nu,mul(l,l)), counts=[0,0,0];for(let u=1;u<q;u++)counts[tr(add(u,mul(a,pow(u,q-2))))]++;
  const k=counts[0]-counts[1];if(counts[1]!==counts[2]||k!==vals[0]-vals[1]||mod(k)!==2)throw Error("Kloosterman");
  freq[k]=(freq[k]??0)+1;
 }
 if(Object.entries(freq).reduce((s,[k,m])=>s+k*k*m,0)!==q*q-1)throw Error("moment");
 console.log({q,nu,freq});
}
```
