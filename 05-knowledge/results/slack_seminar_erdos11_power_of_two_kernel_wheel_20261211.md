# A dyadic square-class wheel for the Erdős 11 carrier capacity

December 11, 2026. Combining [Euler's squarefree-kernel screen](https://app.slack.com/archives/C0CR5PHT4LR/p1796955862791509) with the [coprime Aurifeuilian compartments](slack_seminar_erdos11_aurifeuilian_capacity_20261211.md) gives an upper density below **\(10^{-10537}\)** among odd exceptions in the existing Erdős #11 framework, with the same external Wieferich cutoff. This is an upper-density bound, not a proof that the exceptional set is empty.

## The finite extra square-class register

For each order \(2\le t\le2200\), remove all prime powers with base at most \(P=10^7\) from \(\Phi_t(2)\), then split into the two coprime compartments at \(t\equiv4\pmod8\). Every prime of a surviving compartment \(R\) has exact order \(t\) (any exceptional prime dividing \(t\) has already been stripped). Hence if \(k\) distinct new carriers \(p>B=6.7\cdot10^{15}\) fit, the unique squarefree kernel \(d\) satisfies
\[
 d\le \lfloor R/B^{2k}\rfloor,\qquad
 d\equiv1\bmod H,\quad H=\operatorname{lcm}(2,t),\qquad R/d\ \text{is a square}.
\]
These conditions follow by dividing out the \(k\) carrier squares; the remaining quotient is \(d\) times a square. They need not characterize carrier realizability.

Write \(d=1+Hj\). For each test modulus \(m\in\{64,3,5,\ldots,199\}\), with the odd moduli prime, require \(d\) to be a unit and \(R d\) to be a square modulo \(m\). Unit status is necessary since \(d\mid R\) and all these moduli are coprime to \(R\). The test is periodic in \(j\) with period \(m/\gcd(m,H)\). These periods are pairwise coprime after ignoring periods one. Thus the first block of tests can be enumerated as an exact truncated CRT wheel; the rest can be checked on each surviving \(j\). A CRT representative already larger than the finite interval bound cannot acquire a smaller positive lift in a later step. Any final survivor is tested by exact divisibility and integer square root.

The new cutoff is \(2\cdot10^{11}\). There are 275 nontrivial compartment screens below it, including 58 above Euler's previously stated \(2\cdot10^{10}\) cutoff. No candidate survives all modular tests in this replay and all 275 top capacities can be lowered by one. Those drops are measured against the Aurifeuilian plus nonsquare upper capacities, not against Euler's differently tuned end-to-end run.

## Exact exponential replay

Use the coupled 5,600 layouts and the same directed dyadic secants as in the [previous replay](slack_seminar_erdos11_aurifeuilian_capacity_20261211.md), rebuilt after changing capacities. The tangent intercept now uses the positive series for \(2\operatorname{atanh}((1-a)/(1+a))\) through degree 17, at \(a=29/50\), yielding a more accurate upper bound on \(1-a+a\log a\). With tilt 70,000, the exact integer checker returns
\[
(5600,\ 2392,\ 365215,\ 10537,\ 2044,\ 1887,\ 322,\ [252,(275,275,0,0,58)]).
\]
The fourth entry is the downward-rounded base-ten exponent, using the exact inequality \(2^{3322}>10^{1000}\). The nested counts are screened capacity drops, screens attempted, full modular survivors, viable kernels and screens above the old stated cutoff. See the [standalone replay](../../04-computation/experiments/slack_seminar_erdos11_power_of_two_kernel_wheel_20261211.js) for all pin-downs and integer guards.

Three archive draws used for this pass: [the Collatz Mahler one-bit repair](https://github.com/eliottcassidy2000/math/commit/f63c153f5f7d27506b5cd7bf291ba1a3dda04b93) suggested retaining the full dyadic square class rather than just odd Legendre signs; [the circular permutation schedule](https://github.com/eliottcassidy2000/math/commit/7d525edff0a8396436b8ad01692a6a8c06f2997c) suggested enumerating surviving phase classes directly; the [adaptive cone's exact Farkas obstruction](https://github.com/eliottcassidy2000/math/commit/4fccafa1a26a55434288a1f5313f088abf0c64c8) suggested separating a cheap finite infeasibility certificate from the final exact arithmetic comparison. These are design analogies, not hypotheses used in the estimate.
