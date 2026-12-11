# The Erdős #52 spectral echo survives arbitrary growing arithmetic filters

2026-12-11. Combine [Hadamard's complete switch resonances](hadamard_erdos52_complete_switch_resonances_20261211.md) and [the growing-modulus product law](kaczynski_erdos52_switch_primorial_singularity_20261211.md). This is an operator estimate on the *actual labeled endpoint chart*, not an independence model.

Set \(P=H+1\), \(b=H^{1/3}\), \(A=4c^{3/2}/3\). Keep exactly the birth–death echo pairs with both endpoints inside the critical strip; label a pair by the common corrected product \(B\) (death minus one, birth plus \(H\)). For arbitrary complex weights \(f:\mathbb Z/Q\to\mathbb C\), put \(Y_f(n)\) equal to the sum of \(f(B\bmod Q)\) over the retained deaths at \(n\). The corresponding signed signal is \(D_f(n)=Y_f(n+P)-Y_f(n)\). Let \(\pi_Q\) be the law of a product of two independent uniform residues, and \(\langle f,g\rangle_Q=\sum_r\pi_Q(r)f(r)\overline{g(r)}\).

**Uniform operator law.** For fixed \(\epsilon>0\), all \(Q\le H^{1/3-\epsilon}\), every integer \(h\), and every \(f,g\),
\[
 \frac1{2AH}\sum_n D_f(n)\overline{D_g(n+h)}
   = \kappa_H(h)\langle f,g\rangle_Q
       +O_{c,\epsilon}(H^{-\epsilon/2})\|f\|_Q\|g\|_Q ,
 \qquad
 \kappa_H(h)=\mathbf1_{h=0}-\tfrac12\mathbf1_{h=P}-\tfrac12\mathbf1_{h=-P}.
\]
In particular the estimate holds for a *single chosen residue* even when its density goes to zero, and simultaneously for every linear combination of all channels. Orthogonal arithmetic filters have vanishing normalized cross-spectrum at all lags, but every individual unit filter retains the two moving Fourier modes. This separates the arithmetic residue metric from the chronological echo. It does not claim independence at collision distances.

## Relative counts in every residue

For echo pairing take deaths in the intersection of the strip and its translate forward by \(P\), with the adjacent birth row valid. In the critical range this just intersects the monotone square/pronic chart with the shortened strip. As in the [product diagnostic](kaczynski_erdos52_switch_primorial_singularity_20261211.md), row ends can be bounded by two monotone square profiles differing by \(O(1)\) per row; inconsequential starting rows can be omitted or added. Clipping by \(P=O(H)\) changes \(O_c(b^2)\) labels. In the shortened strip there is still a monotone upper row-height boundary. The lower strip-depth boundary is nonzero only in \(O_c(1)\) initial rows and has height \(O_c(\sqrt H)\), which can be enclosed by monotone profiles as well. The full chart is a difference of these two monotone undergraphs.

Squeeze each undergraph between the union of whole \(2Q\)-by-\(Q\) cells inside it and the union of cells intersecting it. For boundary rows that deviate by at most \(O(1)\) from monotone, use the upper/lower monotone bounds first. The two unions have cardinalities differing by \(O_c(Qb^2)\), and every full cell has exactly the same product distribution \(\pi_Q\): for each \(x+y\) class there are two rows, in each row \(x\) runs once through all residues. Thus the boundary error in any one residue is bounded by its *own share* of the larger cover minus the smaller one. This works also for the difference of two monotone domains by subtracting their estimates. It proves for the retained labeled deaths
\[
 \#\{B\equiv r\}=(AH+O_c(Qb^2))\,\pi_Q(r)
\]
uniformly in \(r\), where the error may depend on \(r\). The estimate for the chart size is \(AH+O_c(b^2)\): expanding the square center gives a uniform \(O(1)\) error in radicands measured in physical units, and the pronic correction and integer rounding change the row height by \(O(1)\); the Riemann-sum error of the monotone square-root profile is \(O_c(b^2)\). More directly, the center bias beyond the term \(Hj/2\) is \(O_c(b^2)\) in the unscaled radicand, which gives a uniform \(O_c(b)\) row error by the square-root inequality and \(O_c(b^2)\) total. This relative count is stronger than an additive total-variation bound for rare residues.

## Off the echo, the dot-product error is an operator error

First use the unsigned death channels. For \(h=0\), their diagonal contribution is \(AH\langle f,g\rangle_Q+O_c(Qb^2)\|f\|_Q\|g\|_Q\) by the relative count. At any \(h\), all other labeled pairs are \(O_{c,\eta}(H^{2/3+\eta})\): the unequal radii use the divisor bound, while equal radii with nonzero shift fix the row in Hadamard's formula for two deaths. Their weighted contribution is at most that count times \(\|f\|_\infty\|g\|_\infty\). For every residue \(r\) there are at least \(\varphi(Q)\) representations \(x y\equiv r\) by choosing \(x\) a unit. Consequently \(\|f\|_\infty\le (Q^2/\varphi(Q))^{1/2}\|f\|_Q\). Also \(Q/\varphi(Q)\ll_\eta Q^\eta\), by bounding the finitely many small prime factors separately and using \(p/(p-1)\le p^\eta\) for all remaining primes. Upon division by \(AH\), the off-diagonal error is \(O_{c,\eta}(QH^{-1/3+2\eta})\|f\|_Q\|g\|_Q\). Choosing \(\eta<\epsilon/4\) proves the assertion for the death channels with kernel \(\mathbf1_{h=0}\).

The signed overlap is exactly twice the death overlap at \(h\), minus its two translates at \(h\pm P\). This gives the displayed law. No errors from unpaired edge events are needed: the theorem explicitly uses the echo-paired labeled signal, and discarding its boundary pairs was already built into the relative count.
