# Alternating run endpoints save a logarithm in angular forecast errors

2026-12-10. The [uniform binary-prefix estimate](https://github.com/eliottcassidy2000/math/commit/9741c3fb5515ce7add03d67e5420c5b31510bcce) bounded the forecast projection error by \(O_{\mathbb P}(\log^2 E)\) using absolute martingale weights. For actual digit runs one can use the cancellation of consecutive **signed endpoints** first. This gives \(O_{\mathbb P}(\log E)\) uniformly over every prefix, and improves the radial-to-boundary error from \(O(p^2)\) to \(O(p)\) in \(L^p\). The argument works in every integer base. It is a projection estimate, not by itself a stronger Brownian coupling rate or a result on the occurrence of Fermat primes.

## Set-up

Let \(b\ge2\), \(T\theta=b\theta\bmod1\), \(g(x)=\log|1-e^{2\pi ix}|\). Take the product of full digit factors \(1+z^{b^j}+\cdots+z^{(b-1)b^j}\) on an arbitrary set of indices. Below the radial cutoff \(J\), let \(e_j\in\{0,\pm1\}\) be the signed endpoints of its \(R\) runs, including a closing endpoint at \(J\) when needed. The boundary log is \(S=\sum_j e_jg(T^j\theta)\). Signs alternate, so the sum of \(e_j\) over any consecutive block is at most one in absolute value. The reverse martingale form uses \(h=g-b^{-1}g\circ T\) and \(w_k=\sum_{j\le k} b^{j-k}e_j\); put \(S_{<L}^{\rm md}=\sum_{k<L}w_k h(T^k\theta)\). The energy \(E=\sum w_k^2\) is comparable to \(R\), by the geometric convolution and its inverse \(e_k=w_k-w_{k-1}/b\).

Let \(Z\) be the centered angular log of the actual product at radius \(\exp(-b^{-J})\), allowing a fixed nonzero rational multiplier, and let \(\mathcal F_L\) be the first \(L\) base-\(b\) digits. For \(p\ge2\) the estimates are
\[
 \|Z-S\|_p=O(p),\qquad
 \left\|\sup_L\left|\,E[Z\mid\mathcal F_L]-S_{<L}^{\rm md}\right|\right\|_p
       =O\big(p+\log(2+R)\big).
\]
Constants may depend on \(b\) and on the fixed multiplier, never on the position or number of digits. In fact the supremum has an exponentially decreasing tail above \(C\log(2+R)\).

## At a prefix, the singular part is the same on a whole suffix of positions

Use \(g(x)=\log x+\log(1-x)+f(x)\), where \(f\) extends smoothly and is Lipschitz on \([0,1]\). At \(k<L\), condition on the prefix and write
\[
 T^k\theta=(a_k+z)/b^{L-k},\qquad z=T^L\theta .
\]
Here \(a_k\) is the integer written by the suffix of the known \(L\) digits starting at position \(k+1\). Moving \(k\) earlier makes \(a_k\) nondecreasing; it also makes \(b^{L-k}-1-a_k\) nondecreasing (the suffix of complemented digits). The conditional projection error of \(\log x\) is
\[
 H_{a_k}(z)=\log(a_k+z)-\int_0^1\log(a_k+t)\,dt.
\]
For \(a\ge1\) the total variation of \(H_a(z)\) as a function of \(a\) is bounded uniformly in \(z\): its derivative is \(1/(a+z)-\int_0^1(a+t)^{-1}dt=O(a^{-2})\), and \(H_1(z)=O(1)\). Thus summation by parts against the \(e_k\)'s bounds all nonzero-\(a_k\) contributions by an absolute constant. The indices with \(a_k=0\) form a terminal interval of positions; there the common error is \(H_0(z)=\log z+1\). Its coefficient sum is at most one and is zero unless that interval contains an actual marked endpoint. If it contains such an endpoint \(k\), then \(T^k\theta=z/b^{L-k}\), so \(|\log z|\le|\log T^k\theta|\). The right-end singularity uses complemented suffixes in exactly the same way. The Lipschitz part costs \(O(\sum_{k<L}b^{k-L})=O(1)\).

The error over **all** prefixes for the boundary endpoint sum is consequently bounded by \(O(1)\) plus a constant times \(\max_{e_k\ne0}|\log\|T^k\theta\||\). Its \(L^p\) norm is \(O(p+\log(2+R))\) by the exponential tail of an individual logarithm and a union bound over \(2R\) endpoints, regardless of the length of the digit range. Terms \(k\ge L\) have conditional mean zero. To replace the endpoint partial sum by \(S_{<L}^{\rm md}\), telescoping costs one boundary term \(b^{-1}w_{L-1}g(T^L\theta)\). Its supremum has the same bound: \(|w|\) are uniformly bounded, \(\sum w^2=O(R)\), and for \(x\ge1\) one can sum the individual tails \(O(\exp(-c x/|w|))\le O(|w|^2e^{-c'x})\). This last step also covers the geometric weight tail beyond all marks.

## Radial replacement with one logarithm, not a sum of moments

Let \(\delta=b^{j-J}\), \(x=T^j\theta\), and \(g_\rho(x)=\log|1-\rho e^{2\pi ix}|\). For \(j\le J\), the exact modulus ratio with \(\rho=e^{-\delta}\) gives
\[
 g_{e^{-\delta}}(x)-g(x)=
 V(x/\delta)+V((1-x)/\delta)+O(\delta),\qquad
 V(t)=\tfrac12\log(1+(2\pi t)^{-2}).
\]
To see the uniform error, the squared ratio is \(\rho+(1-\rho)^2/(4\sin^2\pi x)\). Replacing \(\rho,1-\rho\) by \(1,\delta\) changes its log by \(O(\delta)\). On \(x\le1/2\), \(1/\sin^2\pi x=(\pi x)^{-2}+O(1)\) and the term \(V((1-x)/\delta)\) is \(O(\delta^2)\); use symmetry on the other half. The summed \(O(\delta)\)'s are bounded. In the prefix of length \(J\), \(x/\delta=a_j+T^J\theta\), while \((1-x)/\delta\) is the complemented suffix integer plus \(1-T^J\theta\). These integers are again monotone as \(j\) moves earlier. Since \(V\) is positive and decreasing, summation by parts bounds the signed endpoint log error by
\[
 O\big(1+V(T^J\theta)+V(1-T^J\theta)\big).
\]
Its \(L^p\) norm is \(O(p)\). The original factors at \(j\ge J\) cost \(O(1)\) by doubly exponential radial decay. A fixed rational multiplier costs \(O(p)\) in centered \(L^p\), by factoring it and using the uniform logarithmic tail of each linear factor on concentric circles near the unit circle. Centering doubles at most the total bound. Finally Doob's inequality for \(E[Z-S\mid\mathcal F_L]\) gives an \(O(p)\) error uniformly over prefixes. This completes the claim.

The improvement uses actual run signs: the intermediate integer suffixes can be very long and the individual logarithms can be large. What controls the prefix observer is the bounded *signed* sum on every suffix, not a smaller estimate for an individual martingale increment.
