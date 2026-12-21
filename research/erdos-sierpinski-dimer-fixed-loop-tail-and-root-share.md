# All fixed-loop lower-tail asymptotics for Sierpiński double dimers

Use [Euclid's two-state recurrence](euclid-sierpinski-double-dimer-loop-count.md) and [Heraclitus's one-loop rare event](heraclitus-sierpinski-double-dimer-one-loop-rare-event.md). Let A_k(z), B_k(z) be the loop PGFs at level k for equal and unequal boundary masks respectively. Let N=3^k and b_k=B_k(0). For every fixed j≥0,

    [z^j] B_k(z) ~ b_k (βN)^j/j!,

and for every fixed j≥1,

    [z^j] A_k(z) ~ b_k (βN)^(j−1)/(j−1)!,

where β>0 is given below (approximately 0.08519248973). Thus all fixed positive loop counts with equal masks share the same exponential rate as zero loops with unequal masks. Moreover for fixed j≥3 under equal masks and conditional on exactly j loops,

    P(no loop closes at the root) ~ (j−1)(j−2)/(β² N²).

A single loop is exponentially localized at the root as in the prior result. Three is the first count that can put a rare loop in each of all three children with no root loop; then the exceptional probability is polynomial rather than exponential.

## Proof

Write r_k(z)=A_k(z)/B_k(z). Euclid's polynomial identities give

    r_(k+1)=(r_k³+z)/(1+r_k),
    B_(k+1)=B_k³ (1+r_k)/2,        r_0=B_0=1.

At zero, r_1=1/2 and r_2=1/12. On a sufficiently small closed complex disk |z|≤δ, r_2 has modulus ≤1/4 by continuity. The map above sends |r|≤1/4 into itself for δ≤1/100. Its derivative in r has modulus at most
(3/16+2/64+1/100)/(3/4)²<1/2 on that disk. The early denominators are nonzero after reducing δ if necessary. Thus all r_k are analytic there and uniformly bounded, and for k≥2 the logarithms log((1+r_k)/2) use one common analytic branch. With the real branch at zero for k<2, define

    P(z)=Σ_(l≥0) 3^(-l−1) log((1+r_l(z))/2),
    β=P′(0)=Σ_(l≥0) 3^(-l−1) r_l′(0)/(1+r_l(0)).

The series converges uniformly on a disk; β>0 because the differentiated update preserves nonnegativity at zero and r_1′(0)=1/2. The same series gives P(0)=−γ with γ as in the one-loop note.

Iterating the equation for B_k gives log B_k(z)=N P(z) plus the negative of the omitted tail multiplied by N. This correction is uniformly bounded on the disk, hence its variation between z/N and zero is O(1/N) on every fixed bounded z-disk by Cauchy's estimate on a smaller disk. It follows that B_k(z/N)/b_k→exp(βz), locally uniformly.

Also r_k(0) decreases superexponentially, while the differentiated recurrence gives r_k′(0)→1: the coefficient multiplying the previous derivative tends to zero and the forcing term tends to one. The uniform analytic bound gives a uniform second-order Taylor remainder. Consequently N r_k(z/N)→z and N A_k(z/N)/b_k→z exp(βz). Coefficient extraction gives both formulas. The numerical β above can be reproduced by iterating the pair r=r_l(0), d=r_l′(0), starting from (1,0), updating to
(r³/(1+r), 1/(1+r)+(3r²+2r³)d/(1+r)²) and summing the displayed positive series. This number is illustrative; the proof uses the series.

For localization, let M=3^(k−1), scale the argument to z/M, and use the two terms of A_k=(A_(k−1)^3+z B_(k−1)^3)/2. After dividing each term by b_(k−1)^3/2, the no-root term multiplied by M³ tends locally uniformly to z³ exp(3βz), whereas the root term multiplied by M tends to z exp(3βz). For j≥3 the ratio of coefficients therefore tends, after multiplication by M², to (j−1)(j−2)/(3β)². Replace 3M by N. The result uses the gasket's two boundary types, not the cubic-lattice dimer model or a claim about counts growing with k.
