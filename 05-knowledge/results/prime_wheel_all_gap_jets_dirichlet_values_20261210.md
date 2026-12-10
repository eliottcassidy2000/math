# Physical-gap wheel jets are exact Dirichlet values

[The sparse area product](prime_wheel_sparse_current_crt_euler_product_20261210.md) gives one value for the decimal wheel. [Euler's physical-gap extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796866309989909) gives the entire family of local operators. At an arbitrary odd prime base \(q\), the coefficients themselves can now be evaluated: **every even Taylor coefficient is a single odd Dirichlet \(L\)-value**, with explicit Gauss and sieve factors. This identifies all possible losses of the leading directional moment.

Let \(Q=qL\) with \(L\) squarefree and coprime to \(q\); one may include \(2\mid L\) to use odd candidate addresses. Take two nonprincipal characters \(\alpha,\beta\) modulo \(q\), put \(\theta=\alpha\beta\), and define
\[
 f_\eta(n)=\eta(n)\mathbf1_{(n,L)=1},\qquad
 J(s)=\sum_{n\bmod Q}\bigl[f_\alpha(n)f_\beta(n+s)-f_\beta(n)f_\alpha(n+s)\bigr],\quad
 F(t)=\sum_{s\ge1}e^{-ts}J(s).
\]
Then \(F\) extends analytically across \(t=0\), and is even there. If \(\theta(-1)=1\), the substitution \(n\mapsto -n-s\) shows \(J(s)=0\) identically. For odd \(\theta\), with \(\tau(\eta)=\sum_{a\bmod q}\eta(a)e^{2\pi ia/q}\),
\[
 \boxed{
 [t^{2j}]F(t)=
 \frac{-4i(-1)^j q^{2j}}{(2\pi)^{2j+1}}\,
   \alpha(-1)\tau(\alpha)\tau(\beta)L(2j+1,\bar\theta)
   \prod_{p\mid L}\bigl(p-2+p^{2j}\theta(p)\bigr).
 }
\]

## Proof

Use the negative-exponent finite Fourier transform on the integer cycle. For frequency \(a\) and \(\xi=2\pi a/Q\), transform one term of the skew correlation, reverse frequency in the other, and sum the geometric series in \(s\). This gives the kernel
\[
 D_\xi(t)=\frac1{e^{t+i\xi}-1}-\frac1{e^{t-i\xi}-1}
 =-\frac{i\sin\xi}{\cosh t-\cos\xi}
\]
multiplying \(\widehat f_\alpha(a)\widehat f_\beta(-a)/Q\). The zeroth frequency is absent because the characters have mean zero. The kernel is even, with no singularity at zero for nonzero frequencies. The [cotangent partial-fraction formula, NIST DLMF 4.22.3](https://dlmf.nist.gov/4.22.E3), expressed as a difference of two hyperbolic cotangents, gives
\[
 [t^{2j}]D_\xi(t)=
 -2i(-1)^j\sum_{n\in\mathbb Z}(\xi+2\pi n)^{-(2j+1)}.
\]
For \(j=0\) the sum is symmetric; all higher coefficients are absolutely convergent. CRT gives
\[
 \widehat f_\alpha(a)\widehat f_\beta(-a)=
 \alpha(-1)\tau(\alpha)\tau(\beta)\theta(L)\bar\theta(a)c_L(a)^2 .
\]
After combining the finite frequency sum with the periodized denominators, the terms at positive and negative integers agree, because \(\theta\) and the denominator exponent are both odd. Thus the remaining positive sum is
\[
 \sum_{n\ge1}\frac{\bar\theta(n)c_L(n)^2}{n^{2j+1}}
 =L(2j+1,\bar\theta)\prod_{p\mid L}
    \bigl(1+(p-2)p^{-2j}\bar\theta(p)\bigr),
\]
using \(c_L(n)^2=\prod_{p\mid L}(1+p(p-2)\mathbf1_{p\mid n})\). The finite expansion is valid also at \(j=0\) by the ordinary convergence of the odd nonprincipal Dirichlet series; symmetric truncation of the frequency packets versus consecutive integer truncation changes only boundedly many terms of size \(O(1/N)\) for a fixed wheel. Multiply by \(\theta(L)Q^{2j}\) and refactor to obtain the claimed formula.

The operator factor itself extends to *composite* odd \(q\), without a primitivity assumption on \(\alpha,\beta\) there. Indeed for a new sieve prime \(p\nmid 2qL\) the endpoints have \(p-2+\mathbf1_{p\mid s}\) admissible lifts per original period. The skew base-\(q\) correlation obeys \(J_{\rm base}(ds)=\theta(d)J_{\rm base}(s)\) for every unit \(d\bmod q\) (and odd \(d\) if using a base \(2q\)); rescale the summation variable by \(d\). Expanding over squarefree divisors therefore gives the same commuting dilation factors on each character-product component. The explicit single-\(L\) evaluation above uses primality of \(q\) to evaluate the Gauss factors at all nonzero frequencies.

## Exactly when a sieve step hides the area

Odd \(\theta\) is nonprincipal, so \(L(1,\bar\theta)\ne0\) by Dirichlet nonvanishing, and \(L(2j+1,\bar\theta)\ne0\) for \(j\ge1\) by absolute Euler products. The Gauss factors here are nonzero. A local factor can vanish only for \(j=0\), \(p=3\) and \(\theta(3)=-1\). Therefore adding prime \(3\) can erase the area in a character-product component, but the very next even jet necessarily sees that same component again. At all positive even orders every sieve multiplier is nonzero. Moreover, after removing \(\alpha(-1)\tau(\alpha)\tau(\beta)\), the entire analytic germ depends on the pair only through \(\theta\). This is an exact shared-phase constraint across all modulus-\(q\) character readouts.

For example take \(q=7\), \(\chi(3)=\zeta_6\), \(\alpha=\chi^2,\ \beta=\chi\), so \(\theta\) is the quadratic character and \(\theta(3)=-1\). The wheel 14 has
\[
 F(0)=2+4\zeta_6,\qquad [t^2]F(t)=-\frac{64+128\zeta_6}{7}.
\]
After adding 3 (wheel 42), the first value becomes zero while the second is multiplied by \(-8\). Thus the area's lost direction is recovered with one more metric order. The example does not assert anything about independent thinning in rank distance or consecutive actual primes.

## Integer replay in the basis \(1,\zeta_6\)


```js
const powers=[[1,0],[0,1],[-1,1],[-1,0],[0,-1],[1,-1]],cls=[-1,0,2,1,4,5,3];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function q7(M){
 const W=14*M,S=Array.from({length:W},()=>[0,0]);
 const f=(n,k)=>gcd(n,W)===1?powers[(k*cls[n%7])%6]:[0,0];
 const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c+b*d];
 for(let s=1;s<W;s++)for(let n=0;n<W;n++){
  const a=mul(f(n,2),f(n+s,1)),b=mul(f(n,1),f(n+s,2));
  S[s][0]+=a[0]-b[0];S[s][1]+=a[1]-b[1];
 }
 const T=k=>[0,1].map(i=>S.reduce((x,a,s)=>x+s**k*a[i],0));
 const [a,b,c]=[T(1),T(2),T(3)];
 return [a.map(x=>-x/W),a.map((x,i)=>(-2*c[i]+3*W*b[i]-W*W*x)/(12*W))];
}
if(q7(1)[0].join()!=='2,4'||q7(3)[0].join()!=='0,0')throw Error('constant jet');
if(q7(1)[1].map(x=>Math.round(7*x)).join()!=='-64,-128'||
   q7(3)[1].map(x=>Math.round(7*x)).join()!=='512,1024')throw Error('quadratic jet');

```
