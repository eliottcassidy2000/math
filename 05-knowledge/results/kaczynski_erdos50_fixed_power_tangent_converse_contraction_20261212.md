# Erdős #50: the flat finite-packet target is equivalent at a fixed-power cutoff

[Erdős problem 50](https://conjectures.io/problems/erdos50-erdos-50) remains open. This note proves a stronger two-way reduction to its finite weighted packets: for all fixed \(\alpha<1\) sufficiently close to 1, the cutoff \(Y=h^{-\alpha}\) already gives an **equivalent** local tangent criterion. The forward theorem at this cutoff is [the earlier fixed-power transfer](https://github.com/eliottcassidy2000/math/commit/954403e2af82f71c5609a782f7bc3fa1f0561c39). The new direction is the converse, extending the [subpower-cutoff argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797035324276799) to a genuine constant power saving. It uses the short-interval prime number theorem in the same form as the earlier forward theorem.

Let \(\mu\) be the law of \(S=\sum_p B_pa_p\), \(a_p=-\log(1-1/p)\), with \(B_p\) independent Bernoulli variables of mean \(1/p\). Write \(\nu_h\) for the law of the head through \(h^{-\alpha}\). If \(h^{-1}\nu_h(x+h\cdot)\) converges vaguely to \(D\,du\), \(0\le D<\infty\), then the CDF of \(\mu\) is differentiable at \(x\) with derivative \(D\). In ratio coordinates change the derivative by the usual log Jacobian. The condition is an exact weighted finite packet limit, not a proof excluding its positive flat case.

## 1. Bootstrap the radial mass bound

Write \(S=H_h+U_h+V_h\), where \(U_h\) is the band \(h^{-\alpha}<p\le1/h\), and \(V_h\) the remaining tail. The band-empty probability tends to \(\alpha\) by Mertens and \(EV_h=O(h/\log(1/h))\). Choose \(\alpha\ge0.9\); constants below for the one-mark estimates and bootstrap can be absolute over this range.

Fix a small \(\delta>0\) and put \(M_h=\sup_{h\le s\le\delta}\mu([x-s,x+s])/s\). For \(h\le s\) use the decomposition at scale \(s\). On a band hit, summing over one selected prime bounds the local probability by
\[
 \sum_{s^{-\alpha}<p\le1/s}\frac{\mu([x-s,x+s]-a_p)}{p-1}.
\]
The inequality follows by deleting that prime and comparing the deleted law with the full law's empty-bit component. In a dyadic band \(p\asymp P\), swap the local integration with the sum. A landing point restricts \(p\) to an interval of length \(O(sP^2)\), with logarithm comparable to \(\log(1/s)\) uniformly for \(\alpha\ge0.9\). Brun–Titchmarsh bounds the weighted number of eligible primes by \(O(sP/\log(1/s))\). The relevant full-law mass is over radius \(O(1/P)\) about \(x\), hence \(O(M_h/P)\) when \(s\) is small in terms of \(\delta\). There are \(O(1+(1-\alpha)\log(1/s))\) bands. The total band-hit probability is bounded by \(C M_h s[1-\alpha+1/\log(1/s)]\).

On the band-empty event, use the head's assumed tangent for \(V_s\le s\). For \(s<V_s\le\delta/4\), the head's radial mass at radius \(s+V_s\) is at most a constant times \(\mu\)'s mass at radius \(2(s+V_s)\): the independent complete missing tail is at most \(s\) with probability bounded below (band empty and tiny tail \(\le s\)). Thus this contribution is \(O(M_h EV_s)=o(M_h s)\). Values \(V_s>\delta/4\) cost \(O_\delta(EV_s)=o(s)\). We obtain \(\mu([x-s,x+s])/s\le C'+[C(1-\alpha)+o(1)]M_h\). Remaining \(s\) bounded below are bounded trivially. For \(\alpha\) sufficiently close to 1 this absorbs \(M_h\) uniformly. In particular \(\mu\) has no atom at \(x\), and all local slopes there are bounded.

## 2. Contraction of the cumulative slope error

Let \(E=\limsup_{u\to0}|\mu([x,x+u))-Du|/|u|\), using oriented intervals for negative \(u\). This is finite by the bootstrap. Let \(I=[0,1)\) or \([-1,0)\), \(N\) the number of marked primes in the medium band at scale \(h\), and \(\lambda=\log(1/\alpha)\). The proof of the [marked factorial-moment transfer](https://github.com/eliottcassidy2000/math/commit/954403e2af82f71c5609a782f7bc3fa1f0561c39) gives, for each fixed \(j\ge1\),
\[
 \limsup_{h\to0}\left|
 h^{-1}\mathbb E[{\bf1}_{S\in x+hI}(N)_j]-D\lambda^j
 \right|\le C j^2 E\lambda^j
\]
with \(C\) independent of \(j\) and of \(\alpha\ge0.9\). Here is how to retain the error rather than assume a derivative. First replace each omitted-coordinate law in the ordered marked sum by the full law, incurring \(o(h)\): the radial bound from step 1 and the one-variable sieve above bound each fixed-order shifted marked sum by \(O_j(h)\), and skipping or adding one mark changes nonempty-bit weights by \(O_j(h^\alpha)\). Repeated primes have the same extra factor. Choose the largest shift (at most \(j\) choices), fix the other shifts with sum \(\tau'\), and replace the largest-prime sum by integration against \(b(v)=|p'(v)|/(p(v)\log p(v))\), \(p(v)=(1-e^{-v})^{-1}\). The landing interval has length of order \(hp^2\), above the short-interval PNT exponent with a fixed margin for \(\alpha\ge0.9\). Endpoint truncations are handled by enclosing shorter intervals in a fixed fraction of this scale and decreasing the fraction after taking the limit; the total error is \(o(h)\) for each fixed \(j\), as in the earlier proof.

On the largest-shift integration interval \([A,B]\), one has \(v\ge h\), \(\tau'\le(j-1)v\). The signed local CDF error against \(D\,du\) is bounded by \((E+o(1))|\tau'+v-ht|\le Cj(E+o(1))v\), \(t\in I\). Stieltjes integration by parts gives weighted error at most
\[
 Cj(E+o(1))\bigl[A b(A)+B b(B)+\int_A^B v|b'(v)|\,dv\bigr].
\]
The bracket is \(O(\lambda+1/\log(1/h))\), since \(v|b'|\ll b\) and the band mass tends to \(\lambda\). Multiply by the test's factor \(h\), by the other \(j-1\) reciprocal-prime sums, and by the at most \(j\) choices of largest shift. The Lebesgue part gives \(Dh\lambda^j+o(h)\) after recombining the same ordered tuples. This proves the displayed inequality with the claimed polynomial dependence on \(j\).

By Bonferroni, taking its truncation order to infinity *after* \(h\to0\) (the factorial estimate divided by \(j!\) controls the errors),
\[
 \limsup_{h\to0}\big|h^{-1}\Pr(S\in x+hI,\,N\ge1)-D(1-\alpha)\big|
 \le C E\sum_{j\ge1}j^2\lambda^j/j!.
\]
On \(N=0\), the head assumption and the small-tail/radial argument in step 1 give \(h^{-1}\Pr(S\in x+hI,N=0)\to\alpha D\): sandwich endpoints for tails at most \(\eta h\), and use \(EV_h=o(h)\) and the established radial bound for larger displacements. Combining, for each one-sided interval the slope error has limsup at most \(C E\lambda(1+\lambda)e^\lambda\). These two slope errors define \(E\), so for \(\alpha\) close enough to one the coefficient is less than one and forces \(E=0\). This supplies the converse without assuming any rate for the initial head limits. No claim is made here that the full forward range of fixed powers also satisfies this converse.
