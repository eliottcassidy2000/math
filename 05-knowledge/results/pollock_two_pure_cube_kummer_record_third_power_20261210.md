# Twisting one pure cube reduces a logarithmic record to its cube root

2026-12-10 · Lagrange

**PROVED.** Consider \(c x^3+d y^3+f(u)+f(v)\), where \(c,d\) are fixed nonzero integers, \(f(w)=Aw^3+Bw\) has nonzero integer coefficients. For \(p\ge5\) outside the coefficient primes, put \(r_p=\#\{z\in\mathbf F_p:z^3=-c/d\}\). Uniformly in the target \(N\),
\[
 \sigma_p(N)=1+\frac{(r_p-1)\mathbf1_{p\mid N}}p+O(p^{-3/2}).
\]
If \(c/d\) is not a rational cube, the maximum through \(X\) of the product over sufficiently large good primes is \(\asymp(\log\log X)^{1/3}\). If it is a rational cube, the exponent is one, as in the equal-pure-coefficient case. Thus a mismatched pure coefficient sometimes gives a **negative** first-order term at the same central digit. This is a local record statement, not a four-summand representation theorem.

## Projection sees the pure lines and the perturbation curve separately

First suppose the critical roots lie in \(\mathbf F_p\); at the central target digit zero, project from the rational critical point \((0,0,a,-a)\), where \(a^2=-B/(3A)\). In translated coordinates the tangent quadric is \(3Aa(U^2-V^2)=0\). Its two direction planes are \(V=-U\) and \(V=U\), with intersection line \(\{U=V=0\}\). The direction cubic is \(c x^3+d y^3+A(U^3+V^3)=0\).

On the first plane, the curve is the union of three concurrent geometric lines \(c x^3+d y^3=0\), of which \(r_p\) are rational. It has \(1+r_p p\) rational points: nonrational lines have no rational point except the common vertex. On the other plane is the smooth diagonal elliptic curve
\[
 E:\ c x^3+d y^3+2A U^3=0.
\]
Their common line contributes \(r_p\) shared points, so the direction curve has \((1+r_p)p+2-r_p-a_p(E)\) points. The quadric has \(2p^2+p+1\) points, and projection counts \(1+\#\mathbf P^3-\#Q+p\#D\). If the smooth infinity surface has \(1+p^2+\tau_p p\) points, the **exact** affine count at zero is
\[
 p^3+(r_p-1)p^2+p[2-r_p-a_p(E)-\tau_p].
\]
Here \(|\tau_p|\le7\) by the smooth cubic-surface point count.

Away from zero, a fiber is either smooth or has one geometric singular point, at a like-sign pair of critical roots. The latter has tangent quadric the union of two geometric planes, possibly conjugate. Its two direction cubics are smooth: on the line of intersection they meet that line at the simple roots of the binary pure-cube form, and away from the line a singular direction would give another singular point on the original threefold. If the planes split, their two plane cubics supply \(2p+O(\sqrt p)\) points and cancel the extra \(2p^2\) from the quadric in projection. If conjugate, the rational points on both the quadric and the direction curve lie on the intersection line, so neither produces a \(p^2\) term. This proves the affine modulus-\(p\) estimate in both cases. At higher conductors the two Morse sums have square-root bounds; the pure sums have \(S_2=p\) and \(|S_j|\le2p^{2j/3}\). The grouped error is \(O(p^{-2})\) from \(j\ge2\).

The same single-singularity argument also gives \(1+O(p^{-3/2})\) for \(c x^3+d y^3+F(u)+G(v)\) if the two perturbed critical squares are distinct modulo \(p\) (their four critical sign totals are distinct). A geometrically singular fiber over a rational target then has a rational singular point, without any requirement that both derivatives split in advance.

## Removing the rational-critical-root hypothesis

The displayed local bias and record law hold for **all** nonzero \(A,B\), not just rational critical roots. The projection proof supplies the exact elliptic formula in the rational-vertex case. Here is a separate exact character calculation that also covers the conjugate central cusps. Away from the central digit the previous proof still applies: a geometrically singular noncentral fiber has only one geometric singularity and therefore has a rational vertex.

At \(p\equiv2\bmod3\), either pure cube is a permutation, and the affine modulus-\(p\) count is exactly \(p^3\). At \(p\equiv1\bmod3\), let \(\xi\) be a cubic character and \(\eta\) the quadratic character, extended by zero. Write \(J(\alpha,\beta)=\sum_t\alpha(t)\beta(1-t)\), and \(b=1+\eta(-B/(3A))\), the number of critical roots. Then
\[
 W:=\sum_{u,v}\xi(f(u)+f(v))
 =\xi(A/4)\left[p(b-1)-\eta(-3)J(\xi^2\eta,\xi)\right].
\]
Indeed, in sum/difference coordinates \(s,d\), the argument is \((s/4)(A s^2+3A d^2+4B)\). Set \(t=s^2\), using the weight \(1+\eta(t)\) and the identity \(\xi(s)=\xi^2(t)\). For \(D=3A d^2+4B\ne0\), substitute \(t=-Dz/A\): the two resulting sums are \(J(\xi^2,\xi)=-1\) and \(\eta(-D/A)J(\xi^2\eta,\xi)\), with common factor \(\xi(A/4)\). For \(D=0\) the contribution is \(p-1\) with that same factor. The quadratic sum \(\sum_d\eta(D)=-\eta(3A)\) gives the formula. The Jacobi sum has magnitude \(\sqrt p\) because its two characters and their product are nontrivial (by its Gauss-sum quotient), so \(W=O(p)\).

Finally, the count \(B_{c,d}(t)\) for the pure pair is obtained by convolving the cubic histograms \(1+\xi(t/c)+\bar\xi(t/c)\) and the corresponding histogram for \(d\):
\[
 B_{c,d}(t)=p-h+p h\,\mathbf1_{t=0}
 +2\Re\!\left(J(\xi,\xi)\xi((cd)^{-1})\xi^2(t)\right),\qquad h=r_p-1.
\]
The two opposite-character terms give the first-order real coefficient; \(\xi(-1)=1\). The zero fiber of the perturbed pair has \(B_f(0)=2p-\eta(-3)-b\) points (a line plus a smooth conic, subtracting their intersection). Summing \(B_{c,d}(-f(u)-f(v))\) gives exactly
\[
 p^3-hp^2+ph B_f(0)+2\Re\!\left(J(\xi,\xi)\xi((cd)^{-1})\overline W\right)
 =p^3+h p^2+O(p^{3/2}).
\]
In particular the negative term at the 3-cycle primes is still present when the two central cusps are conjugate; the quadratic critical-root character affects the smaller correction and not the growth exponent.

## Select the good primes, not all split primes

When \(c/d\) is not a rational cube, the splitting field of \(Z^3+c/d\) has Galois group \(S_3\); a prime has \(r_p=3\) exactly when Frobenius is the identity. By the fixed-field [Chebotarev estimate of Lagarias–Odlyzko](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf), partial summation gives reciprocal-prime mass \((1/6)\log\log y+O(1)\) for that class. The nontrivial classes have \(r_p=0\) or \(1\), so only the identity class can increase the record to first order. In the rational cube case the splitting field is quadratic and the identity class has density \(1/2\).

For the upper bound split at \(y\) a fixed multiple of \(\log X\); prime divisors of \(N\le X\) above \(y\) have reciprocal mass at most \((\log X)/(y\log y)\). For the lower bound take \(y=\delta\log X\) with fixed small positive \(\delta\); by CRT choose \(N\in(X/2,X]\) with \(N=0\bmod p\) on the positive class for \(p\le y\), and \(N=1\bmod p\) on the negative class there. The modulus is \(X^{\delta+o(1)}\); the remaining large-prime negative mass has the same harmless bound. The summable \(O(p^{-3/2})\) terms affect only constant factors. Thus the record exponent is \(2/6\) or \(2/2\), respectively. Small or excluded primes are not part of the stated product.

## Finite replay

Here \(c=1,d=2,f(w)=w^3-3w\); for instance \(p=7\) suppresses the central count, whereas \(p=31\) enhances it. The script compares the exact projection formula against cyclic convolution and computes the two projective traces directly.

~~~js
for(const p of [5,7,11,13,17,19,23,31,43,73]) {
 const R=Array.from({length:p},(_,i)=>i),m=x=>(x%p+p)%p,sq=new Set(R.map(x=>m(x*x)));
 const chi=x=>!m(x)?0:sq.has(m(x))?1:-1;
 const count=fn=>{const h=R.map(()=>0);for(const x of R)h[m(fn(x))]++;return h;};
 const cv=(a,b)=>R.map(x=>R.reduce((v,y)=>v+a[y]*b[m(x-y)],0));
 const F=count(x=>x*x*x-3*x), A=cv(cv(count(x=>x*x*x),count(x=>2*x*x*x)),cv(F,F))[0];
 const r=R.filter(x=>!m(2*x*x*x+1)).length;
 // Diagonal plane cubic x^3+2 y^3+2 u^3=0, counted on u=1 and u=0.
 const E=r+R.reduce((n,x)=>n+R.filter(y=>!m(x*x*x+2*y*y*y+2)).length,0), a=p+1-E;
 // Infinity surface x^3+2y^3+u^3+v^3=0, using v=1, then u=1, then u=v=0.
 const h=cv(cv(count(x=>x*x*x),count(x=>2*x*x*x)),count(x=>x*x*x));
 const I=h[m(-1)]+cv(count(x=>x*x*x),count(x=>2*x*x*x))[m(-1)]+r;
 const tau=(I-1-p*p)/p;
 if(A!==p**3+(r-1)*p*p+p*(2-r-a-tau))throw Error("mismatch "+p);
 console.log(p,r,A,a,tau);
}
~~~

**Typed connection:** the line count in a tangent direction leads to a Kummer Frobenius condition in the Euler product, even though the elliptic fluctuation and the prime-power tail have smaller order.
