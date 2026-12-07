# Erdős 50: sum over the largest spoke before comparing tangents

Extends the [weighted-heading cutoff](../erdos50_weighted_tangents_20261207/README.md) for [Erdős problem 50](https://conjectures.io/problems/erdos50-erdos-50). This is a reduction at candidate points, not a solution.

Let \(Y=\sum_pa_pB_p\), \(a_p=-\log(1-1/p)\), with independent Bernoulli \(B_p\) of mean \(1/p\). Let \(\mu\) be its law. Write \(L=\log(1/h)\), \(z=h^{-1}\), and
\[
 y=z/M(h),\qquad M(h)\ge1,\qquad \log M(h)=o(L).
\]
Let \(\nu_y\) be the law of the finite sum at \(p\le y\).

**Theorem.** At any \(t\) satisfying \(\mu([t-r,t+r])=O(r)\) for all small \(r\), the rescaled finite head and full laws agree against every compactly supported Lipschitz function \(g\), with normalized error
\[
 h^{-1}\left|\int g((x-t)/h)\,d(\mu-\nu_y)(x)\right|
       \ll_{g,t} (1+\log M)/L.
\]
Thus every finite-positive-slope candidate also has a flat positive weighted-head tangent at every such cutoff. For example \(y=h^{-1}e^{-\sqrt L}\) works with error \(O_{g,t}(L^{-1/2})\); the mean of the part discarded by this cutoff is not \(o(h)\).

### 1. Separate the far tail

Let \(\mu_z\) be the law through \(z\). The part past \(z\) has mean \(O(h/L)\), by the prime-number bound and partial summation. As in the earlier weighted-tangent proof, conditioning that this independent nonnegative part is at most \(h\) gives \(\mu_z([t-r,t+r])=O_t(r+h)\). Conditional on its displacement \(v\), the integral difference against \(g((x-t)/h)\) is \(O_g(v)\): for \(v\le h\) use its Lipschitz change times \(O_t(h)\) window mass, for \(v>h\) use the \(O_t(v+h)\) mass bound on the encompassing interval (for macroscopic \(v\), total mass 1 suffices). Thus the far tail costs \(O(h/L)\) before normalization.

### 2. Use a localized prime bound for one spoke

For \(y<p\le z\), activating \(p\) has relative weight \(q_p=1/(p-1)\). Let
\(\Lambda=\sum_{y<p\le z}q_p\ll (1+\log M)/L=o(1)\), using dyadic intervals and the prime bound. The probability \(P_0\) of an empty band is \(1-O(\Lambda)\), so \(\mu_z\ge P_0\nu_y\) and the same head-window bound \(O_t(r+h)\) holds for \(\nu_y\).

Uniformly for displacements near \(a\in[h,O(hM)]\), an interval of \(a_p\)-length \(O_g(h)\) has total relative weight \(O_g(h/(aL))\) if \(a\) is a representative of this interval's \(a_p\) values. For \(a=O_g(h)\) use the comparable-size interval \(p\asymp_g z\). Otherwise \(p\asymp1/a\) and \(|a'(p)|=1/[p(p-1)]\), giving a containing prime interval of length \(O_g(hp^2)\). Apply [Montgomery–Vaughan's Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708) to a containing interval of length comparable to \(hp^2\), whose log is \((1-o(1))L\) uniformly since \(p\ge h^{-1+o(1)}\). Each \(q_p\ll a\). This bound is only an upper bound on stars, not an asymptotic for primes at the scale of individual gaps.

### 3. Sum across all nonempty stars

For a fixed head location \(x\), write \(r=t-x\). A nonempty set of \(k\) activated band primes contributes only if its displacement sum lies in \(r+[-Ch,Ch]\) for fixed \(C\) from the test support. At \(r=O_C(h)\) the total window contribution of all nonempty sets is at most \(O(h\Lambda)\) after integrating the head. At \(r>(2C+1)h\), designate the largest displacement (thus smallest prime) in the set. Its size is at least \(r/(2k)\) and, after fixing the other \(k-1\) primes, it lies in an interval of width \(2Ch\). The preceding spoke bound makes its total relative weight \(O_g(kh/(rL))\); if its size is \(O_C(h)\) the same bound follows from \(r/k=O_C(h)\). The weighted sum over the other distinct primes is at most \(\Lambda^{k-1}/(k-1)!\). This procedure only overcounts if restrictions on the other primes are dropped; it does not assume independent head locations at different stars.

The displacement bound also gives \(r=O_C(kMh+h)\). Integrating \(1/r\) over that range against the head costs at most \(O_{g,t}(1+\log(kM))\) by dyadically using \(\nu_y([t-r,t+r])=O_t(r+h)\). Thus the star order \(k\) costs at most
\[
 O_{g,t}\left(\frac{h}{L}
        \frac{k\Lambda^{k-1}}{(k-1)!}\bigl(1+\log(kM)\bigr)\right).
\]
The sum converges uniformly for \(\Lambda\le1\) and costs \(O_{g,t}(h(1+\log M)/L)\). Negative \(r\) farther than \(Ch\) contributes nothing. The empty-star contribution differs from the finite head by \(O(h\Lambda)\). This proves the theorem.

### Boundary of the gain

This estimates the aggregate rather than claiming termwise cancellation. Its guiding move is to sum each landing over the prime that dominates its displacement before taking absolute values on the *head*. At the specified cutoffs there is not enough returning mass in the discarded stars to change a tangent even when their mean displacement is large. A proof of #50 still has to rule out a flat positive tangent in the retained weighted heads, where comparable displacements can cancel in signed tests. In particular taking \(y=h^{-\alpha}\) for fixed \(\alpha<1\) does not make this bound vanish. The proof does not assume or establish a general short-interval prime asymptotic.
