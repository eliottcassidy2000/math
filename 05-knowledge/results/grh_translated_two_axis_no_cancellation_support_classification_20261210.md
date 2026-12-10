# Four or six: the sharp two-axis no-cancellation support, even after translation

The [identity-anchored trace criterion](https://github.com/eliottcassidy2000/math/commit/e3eceb0e25fe495273a3f7a961466fc076f43f94) separates no-cancellation from the stricter [half-plane and real-positivity requirements](https://github.com/eliottcassidy2000/math/commit/f8a55e2dc36c8e23ce9301831514a51cc6652f3e). The remaining question was whether a translated rectangle or a different four- or five-tap array could beat the anchored obstruction. It cannot.

Let the two cyclic final reduction kernels of an exact conductor be \(K_1,K_2\), of orders \(m,n\ge2\). Require the integer probe to vanish on imprimitive characters and to retain every nonzero nonnegative integer combination of primitive-character multipliers. This certifies every possible shared-zero multiplicity assignment; it makes no claim about which assignments actually occur for Dirichlet zeros. Then the optimal support is
\[
 \begin{cases}
 4,&\text{both }m,n\text{ odd, or }\gcd(m,n)\le2,\\
 6,&\text{otherwise}.
 \end{cases}
\]
For instance modulus \(35\) has orders \(4,6\), and four already suffice by trace, despite failure of the four-tap open half-plane test. Moduli \(63\) (orders \(3,6\)) and \(65\) (orders \(4,12\)) really require six, even allowing arbitrary translations and integer weights.

## What minimum support forces

An exact-conductor array has zero sums along each final-kernel fiber, by orthogonality against the characters factoring through the corresponding reduction. A nonzero slice in the first coordinate therefore has at least two taps in the second; there must be at least two first-coordinate slices to cancel. If support is less than six, there are exactly two first-coordinate slices, in the same final fiber, and they are negatives of one another. Thus support is exactly four, in a single rectangle of two final fibers, with weights proportional to \(+1,-1,-1,+1\). This argument uses zero fiber sums, not positivity. Each displacement must generate its full kernel: otherwise some nontrivial restriction already vanishes.

If the anchor of a rectangle lies outside \(K_1\times K_2\), hold its two primitive restrictions fixed and sum its multiplier over every extension with those same restrictions. The anchor's nontrivial quotient class makes this sum zero by character orthogonality on the quotient. Every character in that sum is primitive, and it is a nonnegative integer multiplicity assignment. So any working minimum-support rectangle lies entirely in the two identity fibers.

## Translation inside the kernels cannot rescue a bad pair

Use the two displacements as generators. A translated four-tap multiplier is proportional to
\[
                  z^s w^t(1-z)(1-w),
 \quad z\in\mu_m\setminus\{1\},\quad w\in\mu_n\setminus\{1\},
\]
where \(s,t\) encode the internal anchor. Every indicated restriction extends to a primitive character.

In a bad pair at least one order is even and the gcd is greater than two. Find nontrivial subgroups of roots of orders \(h,k\) in the two axes supporting a nonreal \(z\) and \(w=-z^{-1}\): if the gcd is divisible by four take \(h=k=4\); otherwise take an odd prime \(\ell\) in the gcd, use \(h=k=2\ell\) if both axes are even, or \(\ell\) on the odd axis and \(2\ell\) on the even axis. Now:
* If \(s\not\equiv0,-1\bmod h\), hold any nontrivial \(w\) fixed and sum over \(z\in\mu_h\setminus\{1\}\). The factor in \(z\) sums to \(h(\mathbf1_{s=0}-\mathbf1_{s+1=0})=0\). Do the same for a nonexceptional \(t\) at order \(k\).
* In the remaining cases \(s,t\) are each 0 or \(-1\) in the chosen subgroups. Replacing a root by its inverse turns \(z^{-1}(1-z)\) into the negative of the anchored factor at the inverse root. Thus both axes can be returned to the anchored multiplier, up to a global sign. The selected \(w=-z^{-1}\) gives \((1-z)(1-w)=\bar z-z\), purely imaginary and nonzero. This restriction and its simultaneous conjugate give an exact positive-multiplicity cancellation.

This exhausts all translations, not merely failure of a trace test.

## Upper bounds and the higher-axis support gap

In the good case, use the anchored generator rectangle. For \(\gcd(m,n)\le2\), the corresponding cyclotomic fields are disjoint and the normalized trace factors into two strictly positive factors. When both orders are odd there is also a direct trace bound: for a nontrivial odd-order root, the maximum possible positive normalized cyclotomic trace is \(1/8\) (first occurring at order 15), and the most negative is \(-1/2\). Consequently \(\operatorname{tr}[(1-z)(1-w)]\ge1-1/8-1/8-1/2>0\), with \(\operatorname{tr}\) normalized. A positive trace forbids a zero nonnegative combination. In the bad case symmetrize either axis: use \(2\delta_1-\delta_g-\delta_{g^{-1}}\) there and \(\delta_1-\delta_g\) on the other. The symmetric factor is strictly positive real, while the other factor has strictly positive real part at every primitive restriction. This is a six-tap probe.

More generally, the same slice induction gives a gap in the support spectrum on \(d\) axes: a nonzero exact-conductor array either has exactly \(2^d\) taps in a pure two-tap product, or has at least \(3\cdot2^{d-1}\) taps. Indeed three nonzero slices give the latter bound immediately; with two slices the zero sums force them to be negatives and reduce to the previous dimension. If any pair of kernel orders is a bad pair above, the \(2^d\)-tap product cannot protect all primitive multiplicity assignments: fix all the other restrictions and use the two-axis cancellation. Thus such a conductor needs at least \(3\cdot2^{d-1}\) taps; this lower bound is already sharp for two axes. This is an arithmetic no-cancellation certificate, not a statement that an actual zero occurs with the obstructing vector.
