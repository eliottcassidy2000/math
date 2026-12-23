# Exact annealed Smith-height generating function: real 3→5 spectral transition (147)

Manifest only: 000147-parity-threshold-circuit-size, tree f6ca9c1e03832558572d183a588e54887c12fd32. Independent public tournament/graph probability. [146](https://github.com/eliottcassidy2000/math/commit/e3313df2bb5417450fd480dac5ac0337ce35927b) gave the golden perpetuity of total p-height for uniform distinct odd-composition field/lex profiles. Here recover the ENTIRE limiting empirical Smith exponent distribution as a random measure and its exact mean rational generating function. There is a rigorous change of dominant tail mechanism between p=3 and p>=5.

Allow odd prime p; use actual field Paley tournament blocks when p≡3 mod4, field Paley graph blocks otherwise, restricted to odd block lengths. Peer carry theorem gives full nonzero-Smith exponent polynomial for an inner field block of exponent f:
 P_f(z)=tr(M(z)^f)-2z^f,
 M(z)=[[a,bz],[b,az]], a=(p+1)/2, b=(p-1)/2.
It includes unit factors, so P_f(1)=p^f-1. Peer field inflation adds 2f to every old factor. For reversed block lengths b_j and S_j=sum_(i<=j)b_i, the normalized empirical generating polynomial at total F is
 nu_F(z)=sum_j p^(-S_j) z^(2S_(j-1)) P_(b_j)(z).
Total mass is 1-p^-F by telescoping. Pad the missing mass arbitrarily if a probability is needed.

The golden end law implies convergence in distribution (in total-variation metric on measures on nonnegative integers) to the random probability measure with generating function
 nu(z)=sum_(j>=1) p^(-T_j) z^(2T_(j-1)) P_(B_j)(z),
 where iid B_j positive odd with P(B=f)=phi^-f and T_j cumulative sums. This is stronger than moment convergence: after K blocks, total remaining mass is exactly p^-T_K<=p^-K, uniform in all realizations. Thus truncate and use finite reversed-prefix convergence. Recursively
 nu(z)=p^-B P_B(z)+(z²/p)^B nu'(z).

## Exact annealed generating function
Write x=1/(p phi), y=x z². Taking expectation, initially for |z|<=1, gives
 G(z)=N(z)/(1-y/(1-y²)),
 N(z)=tr[x M(z)(I-x² M(z)²)^(-1)] - 2xz/(1-x² z²).
This follows by summing over all odd B. Thus the averaged Smith-height law is a rational generating function over Q(phi), not only a moment formula.

Let z_*=(p phi²-a phi)/(a phi-1), the positive root of det(I-x M(z))=0. The other possible field pole from det(I+xM(z)) occurs at negative z of magnitude (p phi²+a phi)/(a phi+1)>z_*. The trace series has a genuine simple pole at z_* (largest positive eigenvalue increases strictly there); the subtracted term has nearest poles at +-p phi, farther out. The inheritance denominator has poles at y=1/phi and y=-phi, so its nearest z poles are +-sqrt(p).

For p>=5, z_*<sqrt5<=sqrt(p), since subtracting its numerator from sqrt5 times its denominator gives phi²-sqrt5>0. Thus the unique dominant pole is z_*, with no cancellation because the inheritance denominator stays positive there. The mean mass at exponent e has asymptotic C_p z_*^-e, C_p>0, from the simple pole. For p=3, z_*=(phi+3)/sqrt5>sqrt3. The nearest poles instead come from the inheritance denominator at +-sqrt3. The numerator N is analytic across both, N(sqrt3)>0, |N(-sqrt3)|<N(sqrt3) because it has nonnegative Taylor coefficients and contains both even and odd powers (P_1 and P_3 already suffice). Thus the even/odd leading coefficients from the pair of poles are both positive, and decay at rate 3^-e/2. This is a rigorous 3→5 transition: at 3 the old inherited heights dominate, from 5 onward the inner field carry tail dominates. Paley graph blocks at p5 are UNDIRECTED, so for directed Paley tournament series the comparison is p3 versus p>=7, not a claim that Paley(5) is a tournament.

Numerical z_* values: p3 2.0652476 (actual radius sqrt3), p5 2.1369616, p7 2.1662660, p11 2.1922052, approaching sqrt5 from below. No numerical estimate is needed for the pole comparison.

## Mean moments and relation to the previous theorem
G(1)=1. Differentiating the perpetuity at z=1 gives the exact prior mean of total valuation per vertex; conditional on B, the factor mass p^-B P_B has mean height contribution [B(p^B-3)/2]/p^B and terminal mass 1-p^-B. The inherited part contributes p^-B(2B+E total height), yielding precisely E Y of 146. The second derivative of G prices the average squared Smith height, distinct from variance of the total across random profiles. This explicit matrix form supplies both without simulating compositions.

Roots: [Sierpiński hole parity and trivalent clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-holes-cover-parity-and-trivalent-clocks.md) distinguishes 3 from higher dyadic periods; [common carry split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-common-carry-split-three-sector-pascal-banks.md) preserves the whole local filtration; [MRB Poisson eta seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/mrb-poisson-exponential-cutoff-and-eta-seam.md) similarly isolates a dominant generating singularity instead of an unsigned density. Cauchy's field carry polynomial is the needed peer input, and Kaczynski's recent one-extra-unit Gilbreath cap transition similarly distinguishes which tail mechanism dominates, with no implication between the two problems. This is a precise 3→5 spectral growth transition of named arithmetic profiles, not a statement about random tournaments in general, global absolute shtuka, or the stationary-center Rule30 prize.
