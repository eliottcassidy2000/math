# First metric-dependent correction to totient collision moments

**PROVED**, for fixed nonzero rational residue marks and any fixed real order \(q>1\). The [fractional moment asymptotic](erdos50_totient_fractional_collision_all_real_orders_20261210.md) is independent of the norm at leading order. The next term records the geometric mean of the mark lengths. For integer replicas with a general norm on the difference vector it instead records the lengths of all single-copy directions.

Let the reduced residue classes be modulo fixed \(M\), with marks \(v_a\ne0\); the finitely many exceptional-prime marks are also nonzero and rational. Write \(\mu\) for the law of \(W=\sum_p -\log(1-1/p) B_p v_{p\bmod M}\), \(\ell=\log(1/h)\), and \(C_q=e^{-q\gamma}\prod_p(1+(p-1)^{-q})\). For any norm on the mark space,
\[
 \ell^q\int \mu(B(x,h))^{q-1}\,d\mu(x)
 =C_q\left[1-\frac{q}{\varphi(M)\ell}
                   \sum_{a\bmod M}^{*}\log\|v_a\|
                  +o(1/\ell)\right].
 \tag{1}
\]
In particular if all marks have unit norm, there is no correction at this order.

For an integer \(k\ge2\), let \(Z=(W_2-W_1,\ldots,W_k-W_1)\) and use an arbitrary norm on that product space. Denote the \(k\) single-copy directions for class \(a\) by \(d_{1,a}=-(v_a,\ldots,v_a)\) and \(d_{i,a}\) for \(i\ge2\) by \(v_a\) in position \(i-1\) and zero otherwise. Then
\[
 \ell^k\Pr(\|Z\|\le h)
 =C_k\left[1-\frac{1}{\varphi(M)\ell}
                  \sum_{i=1}^k\sum_{a\bmod M}^{*}\log\|d_{i,a}\|
                  +o(1/\ell)\right].
 \tag{2}
\]
For example with Euclidean unit marks and Euclidean product norm the correction coefficient in (2) is \(-\tfrac12\log(k-1)\). Under a maximum-of-coordinate-norms product norm the coefficient is zero. Leading-order invariance under choosing equivalent norms therefore does not survive to this order.

## The narrow transition band's elementary statistics

Fix \(B\) large, \(K=h^{-1}\ell^{-B}\), and \(L=h^{-1}\ell^B\). Immediately below \(K\), the [quantitative address-agreement bound](erdos50_all_fractional_collision_moments_20261210.md) makes off-address landings negligible to any needed inverse-log order, by taking \(B\) accordingly. Past \(L\) the expected norm of each tail is \(O(1/L)\), so its norm exceeds \(h\ell^{-3}\) with probability \(O(\ell^{3-B})\). Between \(K\) and \(L\) the total selection hazard per copy is \(\lambda=O(\log\ell/\ell)\), and the probability of two or more selections over any fixed number of copies is \(O(\lambda^2)\), by the second factorial moment. For a norm threshold \(c>0\) on a fixed mark direction, a single prime lands at the boundary when \(c\,[-\log(1-1/p)]=h\), i.e. at \(p=c/h+O(1)\). Primes in the tolerance strip \(|c[-\log(1-1/p)]-h|\le 2h\ell^{-3}\) have total hazard \(O(\ell^{-3})\), even by counting all integers there. These estimates are uniform over the finitely many fixed directions.

For any fixed positive threshold lengths \(c_a\), elementary partial summation of the prime number theorem in the fixed residue classes gives
\[
 \sum_a\sum_{\substack{K<p\le c_a/h\\ p\equiv a\bmod M}}\frac1p
   =\frac{B\log\ell+\varphi(M)^{-1}\sum_a^{*}\log c_a}{\ell}
      +O\!\left(\frac{(\log\ell)^2}{\ell^2}\right).
 \tag{3}
\]
Indeed the main term is \(\varphi(M)^{-1}\sum_a [\log\log(c_a/h)-\log\log K]\), and the fixed-modulus prime number theorem with exponentially small log-scale error is more than enough on these ranges. Changing any endpoint by \(O(1)\) is negligible.

## Real orders: exactly one near-scale prime gives the correction

Put \(t=q-1\) and \(f_h(W)=\mu(B(W,h))\). Separate the conditional landing probability into the part matching the Bernoulli prefix through \(K\) and the off-prefix part. By the quantitative bound, the latter has expectation \(O(\ell^{-A})\) for any desired fixed \(A\) (with sufficiently large \(B\)). It changes \(\mathbb E f_h^t\) by \(o(\ell^{-q-1})\): for \(t<1\) use subadditivity and Jensen, and for \(t\ge1\) use the bounded derivative of \(u^t\) on \([0,1]\). The matching part equals \(g_K u(W_{\rm tail})\), where \(g_K\) is the conditional probability of matching the prefix and \(u\) is the chance that the independent target tail lands within \(h\) of the source tail. By independence,
\[
 \mathbb E(g_Ku)^t=\mathbb E g_K^t\,\mathbb E u^t,\qquad
 \mathbb E g_K^t=C_q(\log K)^{-q}(1+o(1/\ell)).
\]
The last estimate uses the quantitative Mertens product and the summable \(p^{-q}\) correction.

Let \(b\) be the total prime hazard in the transition band for the bad single marks, namely those with \(\|v_a\|w_p>h\). Up to \(O(\lambda^2+\ell^{-3})\), the empty source band has mass \(1-\lambda\), the good singleton source band mass \(\lambda-b\), and the bad singleton source band mass \(b\). On a source with empty band and negligible far tail, the target lands with probability \(u=1-b+O(\lambda^2+\ell^{-3}+\ell^{3-B})\). On a good singleton source, \(u=1-O(\lambda+\ell^{-3}+\ell^{3-B})\) because the empty target band suffices off the tolerance strip. On a bad singleton source, \(u=O(\lambda+\ell^{3-B})\) because an empty target band cannot suffice. Exceptional source cases altogether cost \(O(\lambda^2+\ell^{-3}+\ell^{3-B})\) in the expectation. Thus
\[
 \mathbb E u^t
 = (1-\lambda)(1-tb)+(\lambda-b)
      + O_q(\lambda^{1+\min(t,1)}+\ell^{3-B}+\ell^{-3})
 = 1-qb+o(1/\ell).
\]
Taking \(B\) fixed and sufficiently large makes every far-tail term negligible. Apply (3) with \(c_a=\|v_a\|\) and expand \((\log K)^{-q}=\ell^{-q}(1+qB\log\ell/\ell+o(1/\ell))\). The cutoff term cancels, proving (1).

## Integer replicas in a product norm

The same argument can be run directly on \(Z\), using agreement through \(K\) rather than its \(q-1\) moment. The probability of early agreement is \(C_k(\log K)^{-k}(1+o(1/\ell))\). Conditionally, the sole first-order defect in the transition band is a single selected copy at one prime with \(\|d_{i,a}\|w_p>h\). Two or more selections and large far tails have probability \(o(1/\ell)\). Each specified copy at a prime has probability \(1/p+O_k(p^{-2})\), and the summable corrections over this moving band are \(o(1/\ell)\). Summing (3) over the \(k\) copy thresholds gives the bad hazard
\[
 \frac{kB\log\ell+\varphi(M)^{-1}\sum_{i,a}\log\|d_{i,a}\|}{\ell}
       +o(1/\ell).
\]
Again the cutoff dependence cancels. This proves (2) without identifying the different single-copy radii.

**Next test:** the next order contains two-prime transition events and can depend on the angle between marks, not only their lengths. This calculation remains at logarithmic collision scale and does not establish a finite positive derivative for the totient distribution.
