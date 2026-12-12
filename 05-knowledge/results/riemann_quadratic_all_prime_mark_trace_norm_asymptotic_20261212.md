# The exact asymptotic of all-prime marks on quadratic slope carriers

2026-12-12 · **PROVED** for each fixed real quadratic field and fixed admissible normalized positive slope carrier. This sharpens the [dyadic \(O(X^{3/2})\) sheet sieve](https://github.com/eliottcassidy2000/math/commit/554e753ba499ce3dc4e18a5e74fb3161d7aad33b). It is not a construction of an absolute shtuka.

Let \(D>0\) be the fundamental discriminant, \(A\) the ring of integers, \(\Delta=\sqrt D\), \(\varepsilon>1\) a fundamental unit in the first real embedding, and \(\chi_D\) the quadratic character. Fix a unit slope \(\eta\bmod\Delta\) with \(\eta^2=-1\bmod\Delta\), in the [normalized comparison model](https://github.com/eliottcassidy2000/math/commit/22cd2b4aa81f81e5675c2639171de1a08a43b160). Write
\[
 \mathcal D_D=\prod_{\chi_D(p)=-1}(1-p^{-2}),\qquad
 R_D=\prod_{p\mid D}(1-p^{-1}),\qquad
 U_D=\sum_{j\in\mathbb Z}(\varepsilon^{2j}+\varepsilon^{-2j})^{-1/2}.
\]
Then the number \(N_\eta(X)\) of **pointed classes on this carrier** of squared trace norm at most \(X\) is
\[
 \boxed{\,N_\eta(X)=\frac{2\sqrt{2\pi}}3
       \sqrt{\frac{R_D\,\mathcal D_D}{L(1,\chi_D)}}\,
       U_D\,\frac{X^{3/2}}{\sqrt{\log X}}
       \left(1+O_D\!\left(\frac1{\log X}\right)\right)\, .}
\]
The leading constant is independent of \(\eta\). Count marked vectors rather than pointed classes and the answer doubles. For \(\sqrt2\) the pointed constant is approximately **2.88485**.

## Two sheets, different prime exclusions

Represent a mark by \((a,b)/\Delta\), so that \(b\equiv\eta a\bmod\Delta\). In this model a ramified prime requires \(a\) to be a local unit (the slope generator), a split prime reads both local components of \(a\), and an inert prime reads \(b\). Thus \(a\) may have prime-ideal factors only over inert rational primes. Each inert prime generates its sole prime ideal; consequently \(a=\pm\varepsilon^j n\) for a unique exponent \(j\in\mathbb Z\), a positive integer \(n\) supported on inert primes, and a choice of sign. This argument uses ideal factorization, not class number one. The second-sheet rule is \(b\notin pA\) for every inert \(p\). The dyadic or other ramified coset is fixed by \(a\) and entails unitness there.

Both actions force an equivariant rational isometry of this carrier to preserve the two sheets and act by signs on them. A mixed sign cannot preserve the slope congruence because \(\eta\) is invertible modulo the different and \(\Delta\nmid2\) (its norm in absolute value is \(D>4\)). The isometry group is therefore common \(\pm1\), freely acting on nonzero marks.

## Uniform lattice count on the second sheet

In the two real embeddings the covolume of \(A\) is \(\sqrt D\), hence the coset of \(\Delta A\) has covolume \(D^{3/2}\). For any admissible \(a\), its coset \(\eta a+\Delta A\) does not contain zero. To impose inert primitivity, sum the Möbius function over squarefree inert-supported rational divisors \(d\) of \(b\). The constraints \(b\equiv\eta a\bmod\Delta\), \(b\in dA\) define one coset of \(d\Delta A\) by CRT, of covolume \(d^2 D^{3/2}\). A disk of radius \(Y\) contains its volume-predicted count up to \(O_D(Y/d+1)\), uniformly over these cosets, by counting the fundamental cells meeting the boundary. A nonzero \(b\) in the disk has \(d\ll_D Y\), using the integral basis coordinates. Thus the number of valid \(b\)'s in the disk is
\[
 \frac{\pi\mathcal D_D}{D^{3/2}}Y^2+O_D\big((Y+1)\log(Y+2)\big),
\]
where the main sum has absolutely convergent Euler product and truncating it costs \(O_D(Y+1)\). This relative local density is uniform in the moving ramified coset.

## Summing the first-sheet radii

The squared norm is \((\operatorname{Tr}(a^2)+\operatorname{Tr}(b^2))/D\). For \(a=\pm\varepsilon^j n\), write \(A_j=\varepsilon^{2j}+\varepsilon^{-2j}\); this identity holds whether the fundamental unit has norm +1 or -1. The second-sheet disk has radius squared \(DX-A_jn^2\), if nonnegative. The number of possible \(a\)'s below the norm cap is \(O_D(\sqrt X)\) even before the inert restriction, by summing \(\sqrt{DX/A_j}\) over \(j\). Thus the lattice errors total \(O_D(X\log(X+2))\).

Let \(f(n)\) be the inert-supported indicator. Its Dirichlet series for \(s>1\) satisfies, by multiplying the Euler factors,
\[
 \left(\sum_n f(n)n^{-s}\right)^2=
 \zeta(s)\frac{\prod_{p\mid D}(1-p^{-s})}
 {L(s,\chi_D)\prod_{\chi_D(p)=-1}(1-p^{-2s})}.
\]
The fixed-modulus prime number theorem and the [Landau–Selberg–Delange estimate](https://arxiv.org/abs/1710.01389) give
\[
 \sum_{n\le Y} f(n)=C_D\frac{Y}{\sqrt{\log Y}}
      +O_D\!\left(\frac{Y}{(\log Y)^{3/2}}\right),\qquad
 C_D=\sqrt{\frac{R_D}{\pi L(1,\chi_D)\mathcal D_D}} .
\]
The prime indicator has mean \(1/2\) (the inert residue classes), and is bounded and completely multiplicative on prime powers, fitting this fixed-modulus application. Partial summation gives the same estimate weighted by \(1-(n/Y)^2\), with leading constant \(2C_D/3\) because the integral of the weight on \([0,1]\) is \(2/3\).

Use \(Y_j=\sqrt{DX/A_j}\). For the \(j\) with \(Y_j\ge X^{1/4}\), expand \((\log Y_j)^{-1/2}\) around \((\tfrac12\log X)^{-1/2}\), with relative error \(O_D((1+|j|)/\log X)\). The weights \(A_j^{-1/2}\) decay geometrically, so this error is summable. The remaining \(j\) give at most \(O_D(X^{1/4})\) in the weighted first-sheet count by the geometric bound on \(Y_j\). The two signs of \(a\) cancel the division by two for pointed classes. Multiplying the lattice volume, the weight \(DX\), the weighted inert count, and \(\sqrt D\) from \(Y_j\) proves the formula. The same calculation restricted to any one fixed \(j\) shows that the limiting unit-exponent law is proportional to \(A_j^{-1/2}\); this records information not in the total norm count.

## Archive bridges and scope

* [Activated transversal prime banks](https://github.com/eliottcassidy2000/math/commit/a461b2c8f779e0c9f50940ebe71de3e5ae45c4c9): use different codimensions for different kinds of prime restrictions. Here the first sheet has a density-\(1/2\) multiplicative restriction and a square-root logarithm; the second sheet has an absolutely convergent codimension-two Euler product. Combining them as one uniform sieve would misread the power of the logarithm.
* [Rational group-ring Möbius replay](https://github.com/eliottcassidy2000/math/commit/e472b865bce3413ed870cc998427b31dbaf2e1c3): isolate the local conditions in the right coordinates before inversion. Here the congruence fixes a coset across primes and CRT makes the inert Möbius average independent of the actual slope.
* [Delayed cusp poles](https://github.com/eliottcassidy2000/math/commit/078ac6b72c7efe8d933c3ee9cbf9aeab7ab6f343): keep the surviving singular factor separate from the geometric volume. Here the geometric unit exponent sum remains visible even after the arithmetic density has been evaluated. These are methodological links, not global gluing claims.

### Finite illustration at \(\sqrt2\)

The replay uses the [integral orthonormal coordinates in the dyadic model](https://github.com/eliottcassidy2000/math/commit/554e753ba499ce3dc4e18a5e74fb3161d7aad33b). It counts pointed classes exactly up to norm 2,500 and approximates the leading constant by truncating convergent series and products. The finite normalized values need not already be close to the asymptotic constant.

~~~js
const Xs=[25,100,400,1000,2500], X=Xs.at(-1), R=Math.floor(Math.sqrt(X));
const cap=200000, sieve=new Uint8Array(cap+1);const primes=[];
for(let p=2;p<=cap;p++){if(sieve[p])continue;primes.push(p);if(p*p<=cap)for(let j=p*p;j<=cap;j+=p)sieve[j]=1;}
let D=1;for(const p of primes)if(p%8===3||p%8===5)D*=1-1/(p*p);
const unit=1+Math.sqrt(2),L=Math.log(unit)/Math.sqrt(2);
let U=0;for(let j=-80;j<=80;j++)U+=1/Math.sqrt(unit**(2*j)+unit**(-2*j));
const C=(2*Math.sqrt(Math.PI)/3)*Math.sqrt(D/L)*U;
const badA=new Uint8Array(20*X+1),badB=new Uint8Array(20*X+1);badA[0]=badB[0]=1;
for(const p of primes){if(p===2||p>20*X)continue;let s=p%8===1||p%8===7?badA:badB;for(let j=p;j<s.length;j+=p)s[j]=1;}
let count=new Uint32Array(X+1);
for(let i=-R;i<=R;i++)for(let j=-R;j<=R;j++){let f=i*i+j*j;if(f>X)continue;const lmax=Math.floor(Math.sqrt(X-f));
for(let l=-lmax;l<=lmax;l++){const hmax=Math.floor(Math.sqrt(X-f-l*l));
for(let h=-hmax;h<=hmax;h++){const n=f+l*l+h*h;if(!(n&1))continue;
 const a=i-j-l-h,b=j-l,c=i+j+l-h,d=i+h;
 if(!badA[Math.abs(a*a-2*b*b)]&&!badB[Math.abs(c*c-2*d*d)])count[n]++;
}}}
for(let x=1;x<=X;x++)count[x]+=count[x-1];
return {D,U,C,rows:Xs.map(x=>[x,count[x]/2,count[x]/2*Math.sqrt(Math.log(x))/x**1.5])};
~~~
