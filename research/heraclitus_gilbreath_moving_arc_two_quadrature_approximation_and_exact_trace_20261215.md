# Two approximate quadratures versus an exact cyclotomic read on the moving Gilbreath cut

The [exact shared-rank calculation](https://github.com/eliottcassidy2000/math/blob/2dc06904b6ad8d1cd848856b259acaae43a5242c/research/weil-gilbreath-moving-cut-shared-prefix-ranks.md) has width 157 when the 255,255-wheel cut may move by ±100. This is an exact result. In the normalized unit-space L² norm, **two shared real quadratures suffice to leave less than 1.31% squared error for every one of those 201 offsets**, on the full-conductor remainder after proper margins are known. An exact single *algebraic* report encodes the whole integer histogram, but this does not make it a stable two-real-coordinate report. Neither check says anything about the actual counts of consecutive primes in the hypothetical slab.

## The moving family and an integer error certificate

Let W=255255, U its units, N=|U|=92160, and let P be the product of the zero-mean projections on the six CRT coordinates. With u represented modulo W, write f_t(u)=1_{(u−5141−t mod W)≥127627} and T_t=P f_t. The marked interval has length (W+1)/2 and midpoint 196581.5+t before reduction modulo W. Its first real Fourier harmonic on the **full cyclic group** is exactly
```
g_t(u) = cos(2π(u−196581.5−t)/W) / (W sin(π/(2W))).
```
Use P g_t as an approximation. The real and imaginary parts of P exp(2πiu/W) suffice for all t. These two functions admit a shared width-two sequential linear evaluation in any prime order: the complex character factors by CRT, P acts independently on these factors, and multiplication of complex numbers uses two real state coordinates. It is unnecessary to build different prefix states when t is revealed. This is an upper bound, not a claim that width two is the least approximation width at this tolerance.

The replay bounds the squared relative error of a rational approximation by 1302/100000 for all 201 integer t, and also certifies ||T_t||²≥1/8. It does not use floating-point trigonometric values. The trigonometric arguments are reduced to [−π,π]. With D=10⁹, the truncation of π used in the code is within 1/D (for example, apply the alternating series in Machin's identity). Taylor interpolation through degree 26 or 27 has remainder <10^−14 there. After the first term the successive coefficient multipliers have magnitude below one; each fixed-point division therefore contributes at most one unit of rounding which accumulates to at most 91 units in the final sum. The argument error adds at most 2/D by the Lipschitz bound. Replacing 1/(W sin(π/(2W))) by 2/π adds <10^−10, by sin x≥x−x³/6. Consequently the two-quadrature reconstruction, before projection, differs from the true g_t by <5·10^−7 uniformly, including the last angle multiplication. Orthogonal projection contracts L², so the relative RMS error is at most √0.01302+5·10^−7√8; its square is <0.0131.

This approximation certifies a putative histogram cut only with an independent bound on the high-order histogram tilt and enough slack. For counts h, after extracting proper marginals, Cauchy–Schwarz bounds the normalized error by ||P h||₂ · ||T_t−P g_t||₂. A small relative error in the cut vector does not rule out a histogram aimed precisely at the residual. This is consistent with the [reflection witness](https://github.com/eliottcassidy2000/math/blob/c6f561c337bef16c409fcb696f9d7f40f8275c48/research/gilbreath-255255-even-full-conductor-cut-obstruction.md) and the separate [sharper mod-15 route test](https://github.com/eliottcassidy2000/each-problem/blob/0b26dc80c4012959244aa69635ae96fd5c76623f/gilbreath/three-loss-sharp-mod15-two-class-veto.md).

## Exact recovery and its real-precision price

For a squarefree W, the values ζ_W^u for u∈U form a Q-basis of Q(ζ_W): CRT turns them into products of nonzero prime-level powers, each of which is a basis (eliminate 1 via the cyclotomic relation); their number is the degree. Thus the single *exact algebraic element* z=Σ_u h(u)ζ_W^u determines all rational coefficients h(u). In prime coordinates a_p(u)=u(W/p)^(-1) mod p, an explicit trace dual is
```
h(u) = Tr_(Q(ζ_W)/Q) [ z · ∏_(p|W) (ζ_p^(−a_p(u))−1)/p ].
```
Indeed the prime-level trace against a nonzero power is 1 at equality and 0 otherwise, by Tr(1)=p−1 and Tr(nontrivial pth roots)=−1. Tensor traces multiply. This algebraic operation uses all embeddings, so it cannot be counted as an exact linear evaluation of two real coordinates across CRT primes.

Even with all proper margins fixed, recovering the *whole* integer histogram from finite precision in just the one archimedean embedding can be ill-conditioned. The full-conductor lattice has rank D₀=∏(p−2)=22275 and an integral basis of tensors of differences from a fixed reference residue in each prime. Add any binary subcollection of these D₀ tensors to the constant histogram of height D₀. These nonnegative histograms have identical proper margins. Their exponentially many distinct exact z values lie in a disk of radius at most 64 D₀ around the common baseline (every generator has ℓ¹ norm 64). Pigeonholing on a square grid gives two values at distance O(D₀·2^(−D₀/2)). This only obstructs stable **whole-histogram** recovery; the two histograms need not straddle the marked cut. It gives a concrete distinction between exact local trace descent and its quantitative single-place replacement.

## Replay

```js

const P=[3,5,7,11,13,17],W=255255,N=92160,ds=P.map(p=>p-1),U=new Int32Array(N);
for(let x=1;x<W;x++){let j=0;for(const p of P){if(x%p===0){j=-1;break;}j=j*(p-1)+x%p-1;}if(j>=0)U[j]=x;}
function project(a){let st=N;for(const b of ds){st/=b;for(let i=0;i<N;i+=st*b)for(let j=0;j<st;j++){let t=0;for(let k=0;k<b;k++)t+=a[i+j+k*st];for(let k=0;k<b;k++){const m=i+j+k*st;a[m]=b*a[m]-t;}}}return a;}
const D=1000000000n,Pi=3141592653n,DD=D*D;
function trig(z,f){
 z=((z+W)%(2*W)+2*W)%(2*W)-W;
 const x=Pi*BigInt(z)/BigInt(W),xx=x*x;
 let term=f?x:D,s=term;
 for(let j=1;j<=13;j++){
  const t=2*j+f; term=-term*xx/(DD*BigInt(t*(t-1)));s+=term;
 }return s;
}
const scale=f=>Number(2n*D*f/Pi);
const C=Array.from(project(Float64Array.from(U,u=>scale(trig(2*u,0)))),BigInt);
const S=Array.from(project(Float64Array.from(U,u=>scale(trig(2*u,1)))),BigInt);
let first=0n,last=0n;for(let t=-100;t<=100;t++){
 const co=trig(393163+2*t,0),si=trig(393163+2*t,1),A=project(Int32Array.from(U,x=>+((x-5141-t+W)%W>=127627)));
 let norm=0n,err=0n;for(let i=0;i<N;i++){const a=BigInt(A[i]),b=DD*a-C[i]*co-S[i]*si;norm+=a*a;err+=b*b;}
 if(err*100000n>=1302n*norm*DD*DD||norm*8n<BigInt(N)**3n)throw Error('global');
 if(t===0){if(norm!==107591430297600n)throw Error("norm");first=err;}
 last=err;
}
if(first<=0n||last<=0n)throw Error('empty');

```
