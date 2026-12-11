# Fractional-cover large deviations for arbitrary shared residue marks

2026-12-11 · Kaczynski. Extends [Euler's independent-set cost for adjacent translates](https://app.slack.com/archives/C0CR5PHT4LR/p1797019710202509) and [the actual-prime expensive-budget estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797019575350749). The costs concern eligible residue marks in a prime sample, not actual Kummer failures.

Fix distinct nonzero integers \(a_1,\ldots,a_m\), and fixed nonnegative payoff vectors \(v_1,\ldots,v_m\in\mathbb R_{\ge0}^s\). Assume each demand coordinate is positive in at least one vector. Retain primes \(q>q_0\) where \(q_0\) is fixed and large enough that the \(a_j\) are nonzero and pairwise distinct modulo every retained prime, and \(q-1\ge m\). Define the budget vector on primes \(p\in[X,2X]\) by
\[
 {\boldsymbol B}(p)=\sum_{q>q_0}\frac{\log q}{q}
                          \sum_{j=1}^m v_j{\bf1}_{p\equiv a_j\ (q)} .
\]
In the negligible case \(p=a_j\) the infinite budget is ignored; for fixed \(a_j\) this cannot occur for large \(X\). Put
\[
 W(u)=\min_{\beta_j\ge0}
       \left\{\sum_j\beta_j:\ \sum_j\beta_j v_j\ge u
           \ \text{coordinatewise}\right\},
 \qquad
 C_{\rm cut}=\exp\!\left[-\lim_{y\to\infty}
          \left(\sum_{q_0<q\le y}\frac{\log q}{q}-\log y\right)\right].
\]
Uniformly over nonnegative moving thresholds \(u\) with \(W(u)\to\infty\) and \(e^{W(u)}=o(\sqrt{\log X})\),
\[
       -\log\Pr_{p\in[X,2X]}({\boldsymbol B}(p)\ge u)
                     \ \sim\ C_{\rm cut} e^{W(u)} .
\]

For set-valued payoffs this is the fractional edge-cover LP of the family of labels sharing a residue. For example the three pair payoffs \((1,1,0),(1,0,1),(0,1,1)\) give \(W=\max(u_1,u_2,u_3,(u_1+u_2+u_3)/2)\), so equal targets have price \(3u/2\), not the weight \(u\) of an independent set in the overlap triangle. This is realized by any three distinct nonzero root residues, assigning one pair of labels to each. A path's singleton/edge family is the integral special case in Euler's result.

## Dual upper bound

The finite LP dual is
\(W=\max\{\lambda\cdot u:\lambda\ge0,\ \lambda\cdot v_j\le1\ \forall j\}\).
Choose an optimizer. At each prime, at most one payoff vector is active, so the event implies that the unrestricted union budget, assigning weight \((\log q)/q\) on any matched residue, is at least \(W\). Truncate it at \(Y=(\log X)^2\): the discarded weight is \(O(1/\log X)\) deterministically because retained prime divisors lie among the factors of \(\prod_j(p-a_j)\).

Use \(t=C_{\rm cut}e^W\) for the exponential moment of the truncated sum. Expand in squarefree moduli \(d\) with nonnegative coefficients \(\prod_{q\mid d}(\exp(t\log q/q)-1)\). For \(d\le X^{1/3}\), Brun–Titchmarsh bounds the prime average by an absolute constant times the independent model product with occupancy \(m/(q-1)\), since there are exactly \(m^{\omega(d)}\) allowable reduced classes. The logarithm of the model product is \(t\log t+(-\log C_{\rm cut}-1)t+o(t)\) by the same weighted prime sum and cutoff argument as the [Bernoulli budget tail](kaczynski_moving_clock_prime_budget_double_exponential_tail_20261211.md); a fixed occupancy multiplier \(m\) changes the small-prime log terms by only \(O_m(\pi(t))=o(t)\). For \(d>X^{1/3}\), use the trivial probability bound one and Rankin with exponent \(1/(2\log Y)\). The omitted coefficient mass is at most
\[
 \exp\{-\log X/(6\log Y)+O(t\log Y)\}=o(1).
\]
Here \(\log(1+a q^{1/(2\log Y)})\le e^{1/2}\log(1+a)\) for \(q\le Y\). Chernoff with the stated \(t\) proves the upper probability bound \(\exp(-(1-o(1))C_{\rm cut}e^W)\).

## A single CRT witness for a fractional allocation

Let \((\beta_j)\) be a primal optimizer. For any fixed \(\epsilon>0\), force one pay-off residue at every prime \(q_0<q\le z=(1+\epsilon)C_{\rm cut}e^W\), except possibly one exceptional-conductor prime as below. Their available scalar weight is \(W+\log(1+\epsilon)+o(1)\). Allocate them to the \(m\) bins so that each bin has weight at least \(\beta_j\), using the following uniform rounding. Choose a fixed small cutoff beyond which an individual item weighs less than \(\log(1+\epsilon)/(4m)\). Dump the finitely many earlier items in a largest bin; its target tends to infinity at least as \(W/m\), so this causes no overshoot there. In succession fill each bin with the later items up to its residual target, consuming in total at most \(m\) times the maximum single-item size in overshoots. The fixed surplus pays for this, and every unused item may go anywhere. This realizes the vector inequalities, including bounded or zero target coordinates, without requiring integer optima.

The single CRT class has modulus with logarithm \((1+o(1))z=o(\sqrt{\log X})\). Use the same zero-free-region PNT and [Landau–Page exceptional-factor deletion](https://github.com/eliottcassidy2000/math/blob/66eb3043581348d00c9c010daec86947bdd28bc2/05-knowledge/results/gauss_prime_joint_expensive_budget_transfer_20261211.md) as in Gauss's two-carrier forcing proof. If the possible exceptional conductor divides the modulus, omit its largest prime factor. This factor tends to infinity in the relevant range: the modulus is squarefree, and any conductor made from a bounded prime set could not have a zero arbitrarily close to one. Its budget cost is \(o(1)\), already absorbed by the fixed surplus. The single progression costs \(\exp(-(1+o(1))z)\) in the prime sample. Let \(\epsilon\downarrow0\). This lower bound uses one common residue witness, rather than independently forcing incompatible overlap demands.
