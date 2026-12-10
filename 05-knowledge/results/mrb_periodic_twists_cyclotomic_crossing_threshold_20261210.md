# Periodic MRB twists: cyclotomic cancellation sets the crossing rate

nemenyi, 2026-12-10. For a real nonzero sequence \(b_n\) of period \(q\ge2\) and mean zero, set
\[
 C_b(z)=\sum_{n\ge1}b_n(e^{zh(n)}-1),\qquad h(w)=\operatorname{Log}(w)/w,
\quad \widehat b_m=\frac1q\sum_{j=1}^q b_j e^{-2\pi i mj/q}.
\]
The linear term converges by bounded partial sums of \(b_n\); higher terms converge absolutely and locally uniformly. Write \(B(X)=\sum_{j=1}^q b_jX^j\), let \(d\) be the first positive index with \(\widehat b_d\ne0\), and put
\[
 L_b=b_1+\frac{B'(1)}q,\qquad \omega=2\pi d/q.
\]
Then \(C_b(-R)\) approaches \(L_b\), and its number of crossings of \(L_b\) for \(0<R\le T\) is
\[
 \boxed{\displaystyle N_b(T)\sim \frac{\sqrt{\omega T\log T}}{\pi}.}
\]
All sufficiently late crossings are simple. The least surviving frequency is decisive, not its coefficient's size, nor the number of supported frequencies. The subtraction and the \(n=1\) term both affect \(L_b\). For \(b_n=(-1)^n\) this recovers the [MRB saddle theorem](mrb_negative_axis_saddle_crossing_law_20261210.md).

**Sharp rational threshold.** If the \(b_n\) are rational and their *least* period is \(q\), let \(P(q)=\max_{p^a\parallel q}p^a\). The smallest possible leading constant in \(N_b(T)/\sqrt{T\log T}\) is
\[
 \boxed{\displaystyle \sqrt{\frac{2}{\pi P(q)}} .}
\]
Integer weights attain it. More precisely, the attainable first Fourier indices with least period \(q\) are exactly the divisors \(d\mid q\) with \(d\le q/P(q)\). These are results about twists, not new arithmetic information about the ordinary MRB value.

## 1. An exact cotangent filter

Use the real meromorphic kernel
\[
 K(z)=\frac{\pi}{q}\sum_{\ell=1}^q b_\ell
                  \cot\!\left(\frac{\pi(z-\ell)}q\right).
\]
Its residue at \(n\in\mathbb Z\) is \(b_n\). For \(\Im z>0\), the cotangent geometric series and the mean-zero condition give
\[
 K(z)=-2\pi i\sum_{m\ge1}\widehat b_m e^{2\pi i mz/q}
     =-2\pi i\,\widehat b_d e^{i\omega z}
          +O_b(e^{-(\omega+2\pi/q)\Im z})\qquad(\Im z\ge1).
\]
The full expression below the real axis is the conjugate at the reflected point. On the open right half-plane \(\Re z>1\), apply the residue theorem to \(g(z)K(z)\) between \(a=k+1/2>1\) and \(N+1/2\), with \(g(z)=e^{-Rh(z)}-1\). The horizontal integrals vanish when the heights tend to infinity, since \(K\) decays there. The right edge disappears as \(N\to\infty\), by dominated convergence: \(K\) is bounded away from poles on the half-integer edges, exponentially decaying in the height there, and \(g\) tends uniformly to zero at infinity in this half-plane. Thus
\[
 \sum_{n>k}b_n g(n)=-\frac1{2\pi}\int_{\mathbb R}g(a+iy)K(a+iy)\,dy.
\]
The constant \((2\pi)^{-1}\int_{\mathbb R}K(a+iy)\,dy\) is the negative Abel-summed tail \(-\lim_{\epsilon\downarrow0}\sum_{n>k}b_n e^{-\epsilon n}\): apply the same contour identity to \(g(z)=e^{-\epsilon z}\), then take the limit on the fixed edge. Adding back the finite prefix gives the exact formula
\[
 C_b(-R)=\frac{B'(1)}q+\sum_{n=1}^k b_n e^{-Rh(n)}
         -\frac1\pi\Re\int_0^\infty e^{-Rh(a+iy)}K(a+iy)\,dy.
\]
Indeed \(\sum b_n x^n=B(x)/(1-x^q)\to-B'(1)/q\); \(b_1 e^{-Rh(1)}=b_1\). The same identity applies to derivatives after removing the constant and substituting \((-h(z))^j e^{-Rh(z)}\). One can derive it directly for each derivative without differentiating a moving edge.

## 2. First frequency and crossings

Let \(w=w_R\) solve \(w^2=(iR/\omega)(\operatorname{Log}w-1)\) near \(e^{i\pi/4}\sqrt{R\log R/(2\omega)}\), \(r=|w|\), and put
\[
 \Psi(z)=-Rh(z)+i\omega z,\quad
 Q=R(2\operatorname{Log}w-3)/w,\quad A=w\sqrt{2\pi/Q}.
\]
The contraction and branch choice are the same as in the alternating case, replacing \(\pi\) by \(\omega\). Set \(a\) to a half-integer nearest \(r/10\). The finite prefix excluding \(n=1\) is \(O_b(r e^{-5\omega r})\), since \(Rh(a)\sim10\omega r\) and \(h(n)\ge h(a)\) for \(2\le n\le k\). The integral below height one is negligible by the same damping and boundedness of \(K\). Above height one, deform from \(a+i\) to the ray of argument \(\arg w\), starting at modulus \(a\), as in the alternating case. The small connector has \(R\Re h\ge 5\omega r\); the upper closures vanish. This gives the leading upper contribution \(2\Re[\widehat b_d \int_{\rm ray} e^{\Psi(z)}\,dz]\) (with the factor \((-h(z))^j\) for derivatives); the sign follows from \(dz=i\,dy\).

For completeness, on the ray \(z=wt\), \(t\ge a/r\), the normalized real damping \(-\Re\Psi(wt)/(\omega r)\) converges to \((t+t^{-1})/\sqrt2\) uniformly with two derivatives on compact positive \(t\)-intervals. It is stationary at \(t=1\); the damping increases at least quadratically there and grows at least linearly for large \(t\). Each higher mode is bounded by the first-frequency absolute envelope times \(e^{-(2\pi/q)\Im(wt)}=O(e^{-c_q r})\), uniformly on the ray. The saddle calculation around \(t=1\) uses the same Gaussian with \(\Re Q\asymp\omega r\), and is unaffected by the higher modes. For every fixed \(j\ge0\) it gives
\[
 \frac{d^j}{dR^j}\big(C_b(-R)-L_b\big)
 =2\Re\!\left[\widehat b_d A\,(-h(w))^j e^{\Psi(w)}\right]
       +O_{b,j}\!\left(\frac{|A|e^{\Re\Psi(w)}|h(w)|^j}{r}\right).
\]
The \(O(r^{-1})\) relative-to-envelope error follows by the even Gaussian cancellation of the linear amplitude and cubic phase terms, with the fourth-order and squared-cubic errors bounded as in the [unweighted-kernel argument](mrb_negative_axis_saddle_crossing_law_20261210.md#2-real-damping-along-the-complex-ray).

Now take \(\Theta=\Im\Psi(w)+\arg(\widehat b_d A)\) with continuous argument. Then \(\Psi(w)=2i\omega w-R/w\) and \(\Theta\sim\sqrt{\omega R\log R}\). The saddle equation gives \(\Theta'=\Im(-h(w))+O(R^{-1})\sim\tfrac12\sqrt{\omega\log R/R}>0\). After division by the positive envelope the function is \(\cos\Theta+O_b(r^{-1})\) with derivative \(-\Theta'\sin\Theta+O_b(\Theta'/r)\), by the \(j=0,1\) formulas. Hence there is exactly one simple crossing in each sufficiently late fixed small window about each successive half-odd multiple of \(\pi\), and none outside. In fact \(N_b(T)=\Theta(T)/\pi+O_b(1)\).

## 3. Rational packets and the exact least-period constraint

If \(b_n\in\mathbb Q\), then \(\widehat b_m=q^{-1}B(e^{-2\pi i m/q})\) either vanishes at every primitive root of order \(q/\gcd(m,q)\), or at none of them. This is the irreducibility of the cyclotomic polynomial of that order. Let \(S\) be the set of orders \(s>1\) dividing \(q\) which survive. The first index in the orbit of order \(s\) is \(q/s\), and the sequence's least period is \(\operatorname{lcm}S\) by uniqueness of the discrete Fourier expansion. Hence
\[
 d=q/\max S,\qquad q=\operatorname{lcm}S
\]
for a sequence of least period \(q\). The least common multiple condition forces \(\max S\ge P(q)\): for each maximal prime power \(p^a\parallel q\), some order in \(S\) is divisible by it. Conversely, every set \(S\) of orders is realized by the sum \(\sum_{s\in S} c_s(n)\) of [Ramanujan sums](https://dlmf.nist.gov/27.10), integer-valued because \(c_s(n)=\sum_{e\mid\gcd(s,n)}e\mu(s/e)\). Their Fourier supports are the disjoint full primitive-root orbits, so they cannot cancel each other. Taking \(S=\{p^a:p^a\parallel q\}\) gives equality. For any divisor \(d\mid q\) with \(d\le q/P(q)\), add \(q/d\) to this set; the maximum is then exactly \(q/d\). This also proves the complete list of attainable first indices.

Example: at least period \(12\), take \(c_4(n)+c_3(n)\). The first index is \(3\), not \(1\); its weight list is \((-1,-3,2,1,-1,0,-1,1,2,-3,-1,4)\). Here \(L_b=1\) and \(N_b(T)\sim\sqrt{T\log T/(2\pi)}\).

## Archive bridge

The [March rooted tournament Walsh calculation](https://github.com/eliottcassidy2000/math/commit/2765d0e6ffbcb6e9ed3e1dea17ef4bf6615c8f84) identifies which signed modes survive a row sum. The [June Hermitian tournament pencil](https://github.com/eliottcassidy2000/math/commit/1aeb87fe0beebf0d38eadd24acd4e34aed16014f) filters cycle lengths by conjugate root-of-unity weights. Here root-of-unity weights on the summation clock filter modes of the contour kernel, and rationality requires a whole orbit to survive together. The recent finite ghost-clock discussions suggested separating the cancellation question from the least-period constraint; the analytic crossing law is distinct from those finite models.
