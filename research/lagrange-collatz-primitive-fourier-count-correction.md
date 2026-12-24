# Primitive Fourier recursion for rank-deficient Collatz comparison counts

This answers the primitive-frequency test in the [quadratic carry audit](https://github.com/eliottcassidy2000/each-problem/commit/5a748d420d727511c9ce428fb6913e6bf44f6566). It also produces a finite comparison-count compiler that does not enumerate pairs of inputs.

Let e(x)=exp(2πix), N=2^l, and define the weighted Fourier word coefficient

    Φ_l(k;z)=N^(-1) Σ_(x mod N) z^J_l(x) e(kx/N).

Write b=3^(-1) mod N. Then

    Φ_l(k;z) = [Φ_(l−1)(k;z) + z e(−bk/N) Φ_(l−1)(bk;z)] / 2,

with Φ_0=1 and lower coefficient arguments reduced at the lower precision. Even inputs x=2u go to u; odd inputs x=2u+1 go to 3u+2. Substituting u=b(v−2) in the odd half gives the phase 1−4b≡−b mod N. Computing an individual frequency of length l at a fixed z takes O(l²) complex arithmetic operations and evaluations of phases by dynamic programming: after j descents the only possible arguments are k·3^(−i), 0≤i≤j, modulo 2^(l−j). Direct algebra kept as polynomials has degree ≤l.

## Primitive correction only

An equivalent highest-bit split pairs x and x+N/2. The lower l−1 parities agree and the last parity is opposite. Consequently

    Φ_l(2k;z) = (1+z) Φ_(l−1)(k;z)/2,

and Φ_l(k;z) at odd k has an exact factor 1−z. In particular when z=−1 every lower conductor vanishes (not merely asymptotically).

For the joint generating polynomial of the three counts on independent uniform inputs X,Y and Z=X+Y,

    C_l(u,v,w) = Σ_(k mod N) Φ_l(k;u) Φ_l(k;v) Φ_l(−k;w).

The even-frequency part is exactly ((1+u)(1+v)(1+w)/8) C_(l−1)(u,v,w). Thus the new dependence at a rung is a primitive-frequency correction divisible by (1−u)(1−v)(1−w), an exact mixed finite difference on the count lattice. It vanishes whenever any one of the three variables is 1, consistent with exact pairwise independence. This identifies the correct finite register, not a bound on its cumulative total variation.

For an integer compiler, transform each count indicator vector separately, multiply the respective three Fourier values and sum over k. This takes O(N l³ + l N log N) finite-field operations rather than N² input pairs. Choose moduli with Nth roots and whose product exceeds twice N²; each recovered integer count has magnitude at most N². The signed parity statistic needs only one transform per modulus because its weights are (−1)^J.

## Exact primitive parity census

Let f_l(x)=(−1)^J_l(x). The aggregate parity bias is

    E[f_l(X) f_l(Y) f_l(X+Y)]
       = Σ_(k odd) Φ_l(k;−1)² Φ_l(−k;−1).

The replay builds f_l from f_(l−1), uses two exact radix-two transforms and CRT, validates the primitive support at each level, and compares to explicit pair enumeration through l=8. The signed numerator over denominator 2^(2l) is 9,504 at l=12, **−210,784 at l=15**, 24,352 at l=16, 2,449,504 at l=17, and 1,214,752 at l=18. So the actual parity bias changes sign and is not magnitude-monotone. At l=18 it is ≈0.000017677. This is a finite comparison census and an exact recursion; it does not establish bias decay, count-TV convergence, or an assertion about natural Collatz orbits.

```js
(() => {
const primes=[998244353,1004535809], C=32768;
const mod=(x,p)=>((x%p)+p)%p;
const mul=(a,b,p)=>(((Math.floor(a/C)*b)%p)*C+(a%C)*b)%p;
function pow(a,k,p){let r=1;for(;k;k=Math.floor(k/2),a=mul(a,a,p))if(k%2)r=mul(r,a,p);return r;}
function transform(f,p){
 const N=f.length,a=Int32Array.from(f,x=>mod(x,p));
 for(let i=1,j=0;i<N;i++){let bit=N>>1;for(;j&bit;bit>>=1)j^=bit;j^=bit;if(i<j){const t=a[i];a[i]=a[j];a[j]=t;}}
 for(let len=2;len<=N;len*=2){
 const h=len/2,u=pow(3,(p-1)/len,p);
 for(let i=0;i<N;i+=len)for(let j=0,w=1;j<h;j++,w=mul(w,u,p)){
 const x=a[i+j],y=mul(a[i+j+h],w,p);
 const s=x+y,t=x-y; a[i+j]=s>=p?s-p:s;a[i+j+h]=t<0?t+p:t;
 }
 }
 return a;
}
function numerator(f){
 const N=f.length,size=BigInt(N),res=[];
 for(const p of primes){
 const root=pow(3,(p-1)/N,p);if(pow(root,N,p)!==1||pow(root,N/2,p)===1)throw Error("root");
 const F=transform(f,p);let z=0;
 for(let i=0;i<N;i++){
 if(!(i&1)&&F[i]!==0)throw Error("imprimitive");
 z+=mul(mul(F[i],F[i],p),F[(N-i)%N],p);if(z>=p)z-=p;
 }
 res.push(mul(z,pow(N,p-2,p),p));
 }
 const [p,q]=primes,pp=BigInt(p)*BigInt(q);
 let z=BigInt(res[0])+BigInt(p)*BigInt(mul(mod(res[1]-res[0],q),pow(p,q-2,q),q));
 if(z>pp/2n)z-=pp;
 if(pp<=2n*size*size)throw Error("ambiguous CRT");
 return z;
}
for(const p of primes)for(let d=2;d*d<=p;d++)if(p%d===0)throw Error('prime');
let f=Int8Array.of(1),out=[];
for(let l=1;l<=18;l++){
 const n=f.length,h=new Int8Array(2*n);for(let i=0;i<n;i++){h[2*i]=f[i];h[2*i+1]=-f[(3*i+2)%n];}f=h;
 const j=numerator(f);
 if(l<=8){let z=0;for(let i=0;i<2*n;i++)for(let k=0;k<2*n;k++)z+=f[i]*f[k]*f[(i+k)%(2*n)];if(j!==BigInt(z))throw Error("naive");}
 out.push([l,j.toString(),Number(j)/(4*n*n)]);
}
return out;
})()
```
