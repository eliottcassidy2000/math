# A finite positive totient derivative would preserve the medium-prime Poisson process

2026-12-10. Extends [Shannon's polynomial-cutoff tangent](https://github.com/eliottcassidy2000/math/commit/658f559f34a9140d199ad2ad4a994df0489dd101). Deleting all medium primes is one choice of a more general deformation: changing their odds by an arbitrary fixed step profile preserves the same tangent. Thus, if a finite positive derivative exists, conditioning on a shrinking window at that point does not bias the limiting medium-prime selection process.

Write \(Z=\sum_p B_p a_p\), \(a_p=-\log(1-1/p)\), with independent \(\Pr(B_p=1)=1/p\). Let \(F\) be its distribution function, and suppose \(F'(t)=\lambda<\infty\). Fix \(30/43<\alpha<1\), put \(u_p=\log p/\log(1/h)\), and choose any fixed bounded nonnegative step profile \(r(u)\) on \([\alpha,1]\), with finitely many intervals. Define \(r=1\) outside this band. A value \(r=0\) is allowed and deletes those primes. Then for every compactly supported Lipschitz \(g\),
\[
 \lim_{h\downarrow0}
  \frac1h\,\mathbb E\left[g((Z-t)/h)\prod_{p:\,\alpha\le u_p\le1}r(u_p)^{B_p}\right]
   = \lambda\int_{\mathbb R}g(x)\,dx
      \exp\!\left(\int_\alpha^1(r(u)-1)\frac{du}{u}\right).
\]
Take \(0^0=1\). By monotone step bounds the same result applies to continuous profiles. If \(\lambda>0\) and one conditions on \((Z-t)/h\) in a bounded nondegenerate interval, the limiting prime point measure \(\sum B_p\delta_{u_p}\) on \([\alpha,1]\) is Poisson of intensity \(du/u\), independently of the rescaled location, which is uniform on the interval. This is a **necessary condition** at a putative positive derivative, not a proof that such a point exists.

## The signed deformation

For a prime in the band put \(w_p=1/(p-1)\) and \(r_p=r(u_p)\). After multiplying its marked weight by \(r_p^{B_p}\), the factor has mass \(m_p=1+(r_p-1)/p\) and its normalized selection odds are \(r_pw_p\). Compare its normalized law with the original prime factor by convolution with
\[
 C_p\frac{\delta_0+r_pw_p\delta_{a_p}}{\delta_0+w_p\delta_{a_p}}
  =C_p\left[\delta_0+(r_p-1)\sum_{j\ge1}(-1)^{j-1}w_p^j\delta_{j a_p}\right],
 \qquad C_p=\frac{1+w_p}{1+r_pw_p}.
\]
This is an exact equality in the algebra of signed finite measures; the geometric expansion converges absolutely for large \(p\). Its signed mass is one. The product of the \(C_p\)'s is bounded because \(\sum_{h^{-\alpha}\le p\le h^{-1}}1/p=O_\alpha(1)\). The unnormalized product of the masses satisfies
\[
      \prod_p m_p\ \longrightarrow\
      \exp\!\left(\int_\alpha^1(r(u)-1)\frac{du}{u}\right)
\]
by Mertens' prime harmonic asymptotic on the finitely many logarithmic bands, and \(\sum_{p\ge h^{-\alpha}}p^{-2}=o(1)\).

## Why the signed factor preserves the tangent

Expand the signed product. Distinguish the smallest prime, equivalently the largest **base** jump, in each nonempty packet. Shannon's local weighted budget still holds: the absolute weight of a packet with \(\ell\) marks counted with multiplicity is bounded by \(\max(1,\|r-1\|_\infty)^\ell\prod_p w_p^{j_p}\) times the bounded normalization. In the proof of that budget, replace the factor \(2^\ell\) by \([2\max(1,\|r-1\|_\infty)]^\ell\). The Euler product and its first-moment bound remain bounded, and the largest-prime Brun–Titchmarsh estimate has the same \(O(h/(s\log(1/h)))\) scale up to fixed constants. Here \(a_p\ge h\) at the upper endpoint \(p\le h^{-1}\), just as needed for the shell estimate. As a result packets with more than \(J\) marks cost \(O_r(2^{-J}h)\), uniformly in \(h\); repeated primes in the fixed-length packets cost \(o_J(h)\).

For distinct-prime packets with length at most \(J\), fix the other primes and the dyadic shell of the largest base jump. The allowable largest-prime interval is clipped by the chosen profile partition, producing at most its fixed finite number of subintervals. On each, the new marker \(r_p-1\) is constant, and the other markers are already fixed. Therefore the same short-prime replacement applies separately to each piece: at jump size \(s\) the search length is \(\asymp h/s^2\), within [Guth–Maynard's short-interval PNT range](https://arxiv.org/abs/2405.20552) since \(2-1/\alpha>17/30\). Averaging over the differentiated local law at \(t\) gives \(\lambda h\int g\) times the signed mass of each packet, with aggregate error \(o_{J,r}(h)\), exactly as in the original argument. The zero packet uses differentiability directly. Passing \(J\to\infty\) preserves \(\lambda h\int g\) because the total signed mass is exactly one. This proves the formula.

For the probabilistic consequence take \(r=e^{-f}\) on the band. The limiting factor is the Poisson Laplace functional, and using simultaneous \(g\)'s yields independence from window position. Interval indicators can be sandwiched by Lipschitz minorants and majorants, since every product weight is nonnegative and the limiting spatial density is constant. This works for both thinning and exponential-moment profiles. For finitely many disjoint logarithmic subbands, constant choices of \(r\) on each also give the joint Poisson generating function. Values \(r>1\) in the theorem give convergence of the corresponding conditional exponential moments, not just of void probabilities.

[Gauss independently proved the conditional count law via positive marking](https://github.com/eliottcassidy2000/math/commit/c941e923bfc9ffa5a87473fcd5ab3860fd333014). The odds deformation makes the joint local position and arbitrary fixed exponential reweightings explicit in the same identity.
