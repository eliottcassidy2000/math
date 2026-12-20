# Physical sampling: a sharp logarithmic gain from adapting the palette bank

[The adaptive quartic sample bound](https://github.com/eliottcassidy2000/math/commit/d97be1c949f90d3458eb78c423dd397d3def7e00) removes the one-bank rare-event barrier. There is a remaining, sharp distinction between a predeclared schedule of different banks and feedback, and the same argument also covers quintic types and arbitrary confidence. This uses the stated finite class-two palette model, not prime adjacency or an algorithm for evaluating exact probabilities.

Let \(d=4\) or \(5\), let \(D\) be the palette module dimension (a multiple of \(d\)), and let \(M\ge2\) be the number of palette classes in a known family of degree \(d\). The samples are independent fresh tuples conditional on the chosen bank, and only report the joint pass bit of two central relators. With error at most \(0<\varepsilon\le1/3\) on each palette class and a deterministic cap on the total number of draws, the sharp orders are
\[
 \begin{aligned}
 \text{adaptive banks:}\quad &\Theta_d\!\left(Mp^{4(d-1)D+2}\log(1/\varepsilon)\right),\\
 \text{predeclared banks:}\quad &\Theta_d\!\left(Mp^{4(d-1)D+2}\log(M/\varepsilon)\right).
 \end{aligned}
\]
The lower bounds permit banks of arbitrary generator count. A full quintic family has \(M\asymp p^2\), hence total adaptive draw scale \(p^{16D+4}\) at constant error; predeclaring the schedule adds a factor \(\log p\).

## Uniform two-direction information budget

For a bank, let \(P_0\) be its generic-baseline pass rate, preserving all dependent-coefficient terms in the [Fourier-pencil law](https://github.com/eliottcassidy2000/math/commit/e7a0fe793998611c88f445bc6a84540eb1f14688). Write \(P_i=P_0+\Delta_i\) for palette \(i\). If any independent Fourier ratio has nongeneric rank at a degree-\(d\) root, let \(H\ge1\) sum its half-drops over the distinct irreducible degree-\(d\) factors, counted once per polynomial. The principal Pfaffian bound gives generic half-rank \(r\ge dH\), and each half-drop is at most \(H\). As in the quartic bound, an irreducible polynomial contributes at most \(d\) roots in any sampled rational projective orbit, each with \(p-1\) matrix representatives (the stabilizer of a degree \(>2\) point in \(\mathrm{PGL}_2(\mathbb F_p)\) is trivial). The zero Fourier tuple contributes \(P_0\ge p^{-4}\). The total excess satisfies
\[
 0\le\sum_i\Delta_i\le O_d(p^{-3}H\,p^{-2(d-1)DH}).
\]
If no such rank drop occurs the excess is zero. A nonzero relator has one-relator pass probability at most \(p^{-2}+p^{-2D}\), by the one-relator rank formula, so \(P_i\le1/2\) for every informative bank. Both directions of the Bernoulli KL divergence are therefore at most a constant times \(p^4\Delta_i^2\), by the chi-square bound. In particular either directional sum over \(i\) is bounded by \(C_d/\tau\), where \(\tau=p^{4(d-1)D+2}\). This bound is uniform in the chosen bank.

## Two lower bounds

**Adaptive confidence cost.** Under the null, use the very same adaptive rule but draw the selected bank with its generic baseline. The chain rule in the null-to-class direction gives \(\sum_i D(\mathbb P_0\Vert\mathbb P_i)\le C_d T/\tau\), where \(T\) is the draw cap. Stopping early can be padded by dummy draws. For all but at most one class \(i\), the null probability of reporting \(i\) is at most \(1/2\), while its probability under \(i\) is at least \(1-\varepsilon\). Applying relative entropy to the binary report event gives an \(\Omega(\log(1/\varepsilon))\) lower bound on the corresponding divergence, uniformly for \(\varepsilon\le1/3\) (for small \(\varepsilon\) use \(\frac12\log(1/\varepsilon)-\log 2\), and on the remaining compact range use the positive constant gap). Thus \(T\gg_d M\tau\log(1/\varepsilon)\).

**Predeclared extra class-count cost.** Give the classes a uniform prior, and include any independent bank-schedule random seed in the observation. For a fixed schedule, the average of the class-to-null transcript divergences is \(\le C_d T/(M\tau)\) by the reverse directional bound and independence. It bounds the mutual information: the average divergence to a common null is the mutual information plus the divergence of the mixture to that null. Error at most \(1/3\) forces mutual information \(\ge(2/3)\log M-\log 2\), by the conditional entropy bound for the error indicator and the residual label. This gives \(T\gg_d M\tau\log M\) for large \(M\); bounded \(M\) are covered by the confidence lower bound. Combining the two lower bounds gives the stated \(\log(M/\varepsilon)\).

## Matching procedures

The degree-\(d\) companion singleton test uses \(2d\) named generators and has a common baseline across singleton tests, because no rational pencil member is singular. Its baseline is \(O_d(p^{-4})\) (all nonzero Fourier tuples have rank at least \(2(d-1)D\)). Its selected excess is \(\Theta_d(p^{-2(d-1)D-3})\) with a known constant between fixed bounds, including the exceptional marked classes. Thus the empirical mean separates selected and unselected with error \(\eta\) in \(O_d(\tau\log(1/\eta))\) draws, by Bernstein. Running this for every class at error \(\varepsilon/M\) proves the predeclared upper bound.

For the adaptive upper bound use the [balanced knockout](https://github.com/eliottcassidy2000/math/commit/d97be1c949f90d3458eb78c423dd397d3def7e00). In round \(j\), compare the two singleton scores at error \(c\varepsilon\,2^{-j}\) on the match containing the true class. The total error is at most \(\varepsilon\) and the deterministic cost sums \(O(M2^{-j})\) matches at \(O_d(\tau(j+\log(1/\varepsilon)))\) draws each. This removes exactly the logarithm of the number of classes, but not the price of high confidence.

## Atlas transfers

- [Physical reads versus transcript](https://github.com/eliottcassidy2000/math/commit/2fed35df560b77b572bc8b4c0a8b9b4f33392991) distinguishes independent prior schedule information from adaptive observations; this is where the two KL directions split.
- [Physical local edits and read support](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) charges a common resource across all alternatives. Here each palette bank spends a bounded total information budget summed over candidate types.
- [Named broadcast thinning](https://github.com/eliottcassidy2000/math/commit/6a03332b888f2f715b7eeb404d0128e29281022e) separates preservation of the final signal from the observations needed to reveal it. Exact probability codes and sampled codes thus belong to different cost models.
