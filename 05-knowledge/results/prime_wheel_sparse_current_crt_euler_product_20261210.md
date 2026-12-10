# The sparse prime-wheel current has an exact Gaussian Euler product

The [prime-ending chamber work](prime_endings_circulation_wheel_ghost_parity_20261209.md) and [signed wheel model](prime_ending_collatz_wheel_currents_20261209/README.md) prove robust observed orientations for several small wheels. The sparse-retention limit now has an exact all-wheel formula, not a large wheel simulation. Its invariant is the **signed area of the cumulative ending imbalance**, and adding a new sieve prime multiplies that area by one Gaussian integer.

Let \(M\) be squarefree and coprime to \(10\). Read the endings \(a_j\in\{1,3,7,9\}\) of the reduced residues of the \(10M\)-wheel in increasing order. Take \(\chi\) modulo five with \(\chi(2)=i\), and \(\theta=\chi^3\). The two signed area projections have the exact complex value
\[
 \boxed{S(M)=(2-2i)\prod_{p\mid M}(p-2+\theta(p)).}
\]
Here the area is
\[
 S(M)=\sum_{j<\ell}\bigl[\chi^2(a_j)\chi(a_\ell)-\chi(a_j)\chi^2(a_\ell)\bigr].
\]

## Why this area is the sparse current

Let \(J^{(s)}\) be the skew transition count reading \(s\) steps ahead in a period of \(m\) sites, and \(v_j=e_{a_j}-\tfrac14(1,1,1,1)\), whose sum is zero. Centering does not change \(J^{(s)}=\sum_j v_j\wedge v_{j+s}\). The area tensor \(\mathscr A=\sum_{j<\ell}v_j\wedge v_\ell\) does not depend on which site starts the period: moving the initial \(v\) to the end changes only its wedge with the sum of the rest, which is \(-v\). Summing over all \(m\) starts gives
\[
 \sum_{s=1}^m(m-s)J^{(s)}=m\mathscr A.
\]
Indeed a specified forward \(s\)-step pair occurs in \(m-s\) rotated linear words. Since \(\sum_sJ^{(s)}=0\), the [exact thinning generating function](prime_endings_circulation_wheel_ghost_parity_20261209.md) at retention probability \(\varepsilon\) gives
\[
 J_{\rm thin}(\varepsilon)=\varepsilon^2\mathscr A+O_M(\varepsilon^3).
\]
Applying the two character coordinates \(\chi^2,\chi\) to the tensor gives exactly \(S\).

In the older reverse-negation coordinates \(x=J_{13}=J_{79}\), \(y=J_{17}=J_{39}\), the area has \(\Re S=4(x+y)\) and \(\Im S=-4(x-y)\) by evaluating the six elementary wedges. Thus the observed chamber \(x>y>0\), for strictly nonzero leading channels, is exactly
\[
 -\pi/4<\arg S<0\pmod {2\pi}.
\]
For \(M=21\), \(S=20-4i\), hence \(x/y=3/2\), recovering the previously computed sparse ratio for the 210-wheel. The 30-wheel \(M=3\) has \(S=4\) and hence lies on \(x-y=0\) to leading order, consistent with its higher-order separation. Importantly, changing the sieve set does **not** preserve the chamber: \(M=39\) (wheel 390) gives \(44+4i\), on the opposite side of \(x-y=0\) for all sufficiently small nonzero retention. Even if one insists on including the entire 210-wheel, adjoining primes \(13,23,43,53,73,83\) gives a positive imaginary part, \(642118560\).

## CRT proof without enumerating a wheel

Put \(L=2M\) and \(Q=5L\). On the integer cycle of length \(Q\) define \(f_\eta(n)=\eta(n)\mathbf1_{(n,L)=1}\), for \(\eta=\chi^2,\chi\), with characters zero on multiples of five. These have mean zero; the added zero addresses do not change the area. Use the negative-exponent finite Fourier transform. The cyclic primitive \(P_f(n+1)-P_f(n)=f(n)\) gives
\[
 \sum_n(P_f(n)g(n)-P_g(n)f(n))
 =-\frac iQ\sum_{t=1}^{Q-1}\widehat f(t)\widehat g(-t)\cot(\pi t/Q).
\]
Indeed the two reciprocal differences of the shift eigenvalue subtract to \(-i\cot(\pi t/Q)\). CRT gives the product of transforms, up to a factor depending only on the characters, as
\[
 \theta(L)\bar\theta(t)c_L(t)^2 .
\]
Here \(c_L(t)\) is the Ramanujan sum; the transform modulo five is a Gauss sum times the conjugate of the frequency character, and the inverse of \(L\) in that character gives the prefactor \(\theta(L)\).

For squarefree \(L\),
\[
 c_L(t)^2=\prod_{p\mid L}[1+p(p-2)\mathbf1_{p\mid t}].
\]
Expand over \(d\mid L\), and substitute \(t=dj\) in each term supported on \(d\mid t\). Let \(N=L/d\). Summing over the classes \(j\equiv z\bmod5\) uses
\[
 \sum_{a=0}^{N-1}\cot\!\left(\frac{\pi(z+5a)}{5N}\right)
 = N\cot(\pi z/5)\qquad(1\le z\le4).
\]
This follows by logarithmic differentiation of the elementary sine multiplication identity. Thus the normalized term for \(d\) differs from the common fixed mod-five cotangent sum by \(\bar\theta(d)/d\). Refactoring gives \(\theta(L)\prod_{p\mid L}[1+(p-2)\bar\theta(p)]\), or \(\prod_{p\mid L}(p-2+\theta(p))\). Dividing out the fixed prime \(2\) and calibrating the four-letter \(M=1\) area gives \(2-2i\). Repeating a wheel by taking higher powers of already present sieve primes simply repeats a closed polygon and scales its area.

## Consecutive primorials eventually stay in the sparse chamber

For the wheel containing all primes up to a cutoff, the argument has a limit. The classical fixed-modulus prime number theorem in progressions gives convergence of \(\sum_p\theta(p)/p\) by partial summation; continuity from the absolutely convergent Euler product then identifies the corresponding Euler phase of \(L(1,\theta)\). Removing the factor at \(2\) and correcting the denominators \(p\) to \(p-2\), the limiting phase is
\[
 -\frac{\pi}{4}+\arg L(1,\theta)+\arctan(1/2)
 +\sum_{\substack{p>2\\p\equiv2,3\ (5)}}\operatorname{sgn}\Im\theta(p)\,
   [\arctan(1/(p-2))-\arctan(1/p)].
\]
The correction sum is absolutely convergent. The \(p=3\) term combines with the first and third terms to \(\arctan(1/7)\); the \(p=7,13\) terms are \(-\arctan(1/18)\) and \(+\arctan(1/72)\). The absolute tail is at most \(1/15\), by summing \(1/(n-2)-1/n\) over odd \(n\ge17\). The elementary mod-five series gives
\[
 3/4<\Re L(1,\theta)<87/100,\qquad
 1/6<-\Im L(1,\theta)<1/6+\zeta(2)/25 .
\]
For the real part, group \(1/(5j+1)-1/(5j+4)\); each tail term is bounded by \(3/[25j(j+1)]\). For the imaginary part, group \(1/(5j+2)-1/(5j+3)\) in absolute value. In particular \(-1/3<\arg L(1,\theta)<-\arctan(50/261)\). The lower limit bound is greater than \(-1/3-1/18-1/15>-\pi/4\); the upper is at most
\[
 1/7-\arctan(50/261)-\arctan(1/18)+1/72+1/15<0
\]
(for example apply \(\arctan t>t-t^3/3\) in the two negative terms). This puts all sufficiently large consecutive primorial wheels in the strict observed chamber at **sufficiently sparse retention for that wheel**. It is not uniform over retention rate or a claim about actual consecutive primes.

### Integer replay


```js
const chars={1:[1,0],3:[0,-1],7:[0,1],9:[-1,0]},sq={1:1,3:-1,7:-1,9:1};
const gcd=(a,b)=>b?gcd(b,a%b):a;
function area(M){
 let w=0,x=0,y=0,A=0,B=0;
 for(let j=1;j<10*M;j++)if(gcd(j,10*M)===1){
  const a=j%10,c=chars[a],s=sq[a]; A+=w*c[0]-s*x; B+=w*c[1]-s*y;w+=s;x+=c[0];y+=c[1];
 }
 if(w||x||y)throw Error('not closed');
 return [A,B];
}
const lookup={1:[1,0],2:[0,-1],3:[0,1],4:[-1,0]};
function product(P){
 let A=2n,B=-2n;
 for(const p of P){
  const [x,y]=lookup[p%5],R=BigInt(p-2+x),I=BigInt(y);
  [A,B]=[A*R-B*I,A*I+B*R];
 }
 return [A,B];
}
const check=[[[],[2,-2]],[[3],[4,0]],[[3,7],[20,-4]],[[3,7,11],[200,-40]],[[3,7,11,13],[2240,-240]],[[3,13],[44,4]]];
for(const [P,ans] of check){
 const c=product(P),M=P.reduce((a,b)=>a*b,1);
 if(c.join()!==ans.join()||c.join()!==area(M).join())throw Error('area formula small control');
}
for(const P of [[3,7,13,23,43,53,73,83],[3,7,11,13,17,19,23,29,31]]) {
 const z=product(P);console.log([P,z.map(String)]);
}

```
