# The commensurate pair-tile rejection phases

Read the atlas's [spectral rejection rate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/repeated-lucas-shells-fourier-rejection-rate.md), [Gaussian resonance](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gaussian-angle-resonance-in-guarded-xor.md), and [phase-zero threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/lucas-tile-phase-zero-exact-guard-threshold.md). Use [Shannon's general two-peak theorem](https://github.com/eliottcassidy2000/math/commit/27ed5f988f701d703daa2f3431451e8187d81ffb) and [Gauss's two fair prefactors](https://github.com/eliottcassidy2000/math/commit/9f9a12fc679c6147fe21b7967b87f42579ad2920). A Fourier peak angle can be rational in units of π without its **peak value's phase** being rational. It takes both for a periodic prefactor.

For pair-AND tiles at bias p set t=p/(1−p). The signed symbol is P(z)=(1+2tz−t²z²)/(1+t)². In its strict two-peak regime put θ=acos((1−t²)/(2t)), c=cos θ, s=sin θ>0. The maximum modulus is M. At the positive peak let α be the phase of P, μ its local phase slope, and D the negative second derivative of log P(e^(iθ)) with respect to θ. Then
```
α = θ − arcsin(s/√2),       μ = 2t²/(1+t²),
D = s²/(2(1+c²)) − i s/(2√(1+c²)).
```
Strip off e^(iθ) to get the unnormalized symbol U=2t+(1−t²)cos θ−i(1+t²)sin θ. Its real part at the peak is (1+t²)²/(2t); its squared modulus is 2(1+t²)². Thus the phase decrease ψ=θ−α is acute and sin ψ=s/√2. The real part of D follows from the concave quadratic for |P|² as a function of cos θ. For the imaginary part, U''=2t−U and U'/U is purely imaginary at the maximum, so Im D=−t s/(1+t²). One derivative gives μ.

## Rational peak angles: three commensurate exceptions

Suppose θ/π is rational. Then the normalized best rejection J_b/M^b has periodic leading prefactors only in the following three cases:
```
θ = π/2:           p=1/2,             α=π/4,      two distinct parity constants;
θ = π/4, 3π/4:     t=(√6∓√2)/2,       α=π/12,7π/12,
                    three distinct leading prefactors, of period three.
```
At every other rational peak angle the normalized rejection has a **nondegenerate interval of subsequential limits** as the integer tile count b varies. For example θ=π/3 (p=(3−√5)/2) uses three coefficient residue classes modulo π, yet its leading phase is incommensurate.

**Arithmetic.** If α/π is also rational then so is ψ/π, and the phase identity gives 2cos(2ψ)=1+cos(2θ). The left side is an algebraic integer; thus cos(2θ) is an algebraic integer. Every conjugate of it has absolute value at most one, being a half-sum of inverse roots of unity. If it is nonzero and its own absolute value is strictly below one, its nonzero integer norm would have absolute value below one, a contradiction. Therefore cos(2θ) is 0 or ±1. After excluding the endpoint peaks these are precisely θ=π/4,π/2,3π/4. Conversely those give ψ=π/6,π/4,π/6. The fair case's two distinct values are known from Gauss's analysis.

**Why irrational α cannot be lost from this register.** Write θ/π in lowest terms with denominator h. Shannon's two-peak formula gives the following prefactor function at δ=bα, up to o(1):
```
C_h(δ) = 2/√(2π) · ∫_R (1/h) sum_{j=0}^{h−1}
           |Re(exp(i(δ−jθ)) D^(−1/2) exp(−x²/(2D)))| dx.
```
It has period π/h and its first allowed Fourier harmonic is nonzero. Expand |cos|: its coefficient at order 2h is nonzero, the h-point averaging retains that coefficient, and integrating the remaining quadratic phase multiplies it by a nonzero Gaussian integral (a+iy)^(−1/2) times a nonzero scalar, with a>0. Thus C_h is continuous and not constant. For irrational α/π the sequence bα modulo π/h is dense, giving the full range of C_h as limit points. This density is for all integer b, **not** an assertion along the lacunary b=2^k permitted by literal full Lucas pair tilings.

## Rational nonfair biases: a single limit

If p is rational and not 1/2, and lies in the interior two-peak regime, θ/π is irrational. Otherwise rational 2cos θ would be an algebraic integer, hence an integer. The only interior choices for cos θ would be −1/2,0,1/2: either nonzero choice requires irrational t and zero requires p=1/2. The irrational-angle part of the two-peak theorem now gives
```
lim_b J_b/M^b = (4/π) sqrt(|D|/Re D)
             = (4/π) (1+(1+c²)/s²)^(1/4).
```
In particular fixing a rational bias arbitrarily close to 1/2 gives a single limiting constant, even though exactly 1/2 has two. This is not a uniform approximation for biases varying with b; [the independent detuning result](https://github.com/eliottcassidy2000/math/commit/fdbdf9fc46786cda454e83bc0a18868f65366c26) treats a particular shrinking window. All claims are for offline rejection, not online deadlines or prime data.

## Replay

```js
const rt2=Math.sqrt(2),rt6=Math.sqrt(6);
for(const [t,h,a] of [[(rt6-rt2)/2,Math.PI/4,Math.PI/12],[1,Math.PI/2,Math.PI/4],[(rt6+rt2)/2,3*Math.PI/4,7*Math.PI/12]]){
 const x=Math.acos((1-t*t)/(2*t));
 if(Math.abs(x-h)>1e-12||Math.abs(x-Math.asin(Math.sin(x)/rt2)-a)>1e-12)throw Error("phases");
}
let A=[1n];const p=1/3,c=3/4,s=Math.sqrt(1-c*c);
const M=Math.sqrt(2)*((1-p)**2+p*p), expected=4/Math.PI*(1+(1+c*c)/(s*s))**.25;
for(let b=1;b<=2048;b++){
 const B=Array(A.length+2).fill(0n);
 A.forEach((x,i)=>{B[i]+=4n*x;B[i+1]+=4n*x;B[i+2]-=x;});A=B;
 if(b===2048){
   const S=A.reduce((a,x)=>a+(x<0n?-x:x),0n),k=Math.floor(b*Math.log2(9*M))-48;
   const v=Number(S>>BigInt(k))/2**(b*Math.log2(9*M)-k);
   if(Math.abs(v-expected)>.015)throw Error("fixed-angle asymptotic spot check");
 }
}
```
