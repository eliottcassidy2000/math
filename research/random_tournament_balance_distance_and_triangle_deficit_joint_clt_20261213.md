# Joint Gaussian fluctuations of random tournament balancing distance and triangle deficit

For a uniform labeled tournament on \(n\) vertices, let \(L,D\) be the physical blue/black and single-arc distances to maximum cyclicity, and let \(J\) be the cyclic-triangle deficit from that maximum. Use the [distance-to-balanced-score identity](https://github.com/eliottcassidy2000/math/blob/0dee06b84c470a709851f456c88864135502143a/research/heraclitus_blue_black_metagraph_exact_geodesic_to_balanced_peak_20261213.md) and [Nemenyi's high-probability direct reversal theorem](https://github.com/eliottcassidy2000/math/blob/18f1c84aacea64474b4e744f810dba785e547388/research/random_tournament_gap_vanishes_at_balanced_layer_20261213.md) as inputs. The following law is over independent fair labeled arcs, not over unweighted isomorphism classes.

Put \(\delta_n=1\) for even \(n\), otherwise zero. Then
$$
\left(
 \frac{L-n^{3/2}/(2\sqrt{2\pi})+\delta_n n/4}{n},\
 \frac{J-\{n(n-1)-\delta_n n\}/8}{n^{3/2}}
\right)
\ \Longrightarrow\
 N\!\left(0,\begin{pmatrix}
 (1-2/\pi)/16 & \sqrt{2/\pi}/32\\
 \sqrt{2/\pi}/32 & 1/32
 \end{pmatrix}\right).
$$
The same is true with \(D\) in place of \(L\). In particular, centering at the leading distance term alone would give two different normalized means, zero at odd order and minus one fourth at even order. The limiting correlation with cyclic-triangle deficit is \(1/\sqrt{\pi-2}\). Both coordinates may equivalently be centered at their exact expectations.

## 1. Centering identities

Write \(m=n-1\), \(\mu=m/2\), and \(U_i=2(d_i-\mu)/\sqrt m\). Each \(U_i\) has the law of a normalized length-\(m\) fair sign sum. Set \(Z=\frac12\sum_i|d_i-\mu|=(\sqrt m/4)\sum_i|U_i|\). At odd order \(L=Z\). At even order choose balanced scores by assigning ceiling \(\mu+1/2\) to half the vertices. Choosing the ceiling precisely at positive deviations, and the floor at negatives, would give \(Z-n/4\). To respect the quota, flip the target choice of \(|N_+-n/2|\) vertices, where \(N_+\) counts positive deviations; each flip costs exactly \(1/2\) in half the sum of absolute differences. Therefore
$$
L=Z-n/4+\tfrac12|N_+-n/2|.
$$
Conditionally on their shared arc, two sign-of-score indicators have independent external sums and opposite conditional slopes, so their covariance is nonpositive. By reflection each has mean \(1/2\). Hence \(\operatorname{Var}N_+\le n/4\), and the last correction has \(L^2\) size \(O(\sqrt n)\).

The elementary binomial mean is \(\mathbf E|U_i|=\sqrt m\,2^{1-m}\binom{m-1}{\lfloor(m-1)/2\rfloor}\). This follows by reflection and the adjacent coefficient difference identity \( (2j-m)\binom mj=m(\binom{m-1}{j-1}-\binom{m-1}j)\), summing over \(j>m/2\). Stirling gives \(\mathbf E|U_i|=\sqrt{2/\pi}+O(m^{-1})\), which proves the displayed centering for \(Z\) up to \(O(\sqrt n)\).

Each transitive triangle has one vertex pointing to both others, so its number in the tournament is \(\sum_i \binom{d_i}{2}\). Subtract the balanced minimum, using \(\sum_i(d_i-\mu)=0\). This gives exactly \(J=(m/8)\sum_i U_i^2-\delta_n n/8\), with \(\mathbf E U_i^2=1\), proving the second centering.

## 2. The shared arcs disappear from the leading even-function moments

For real \(a,b\), let \(X_i=a(|U_i|-\mathbf E|U_i|)+b(U_i^2-1)\). We prove the moments of \(n^{-1/2}\sum_iX_i\) tend to Gaussian moments. Fix moment order \(h\), and consider a term using \(k\) distinct vertices. Condition on all arcs among those vertices. The external sign sums are independent, and \(U_i=(S_i+t_i)/\sqrt m\), where \(S_i\) is an independent length-\(n-k\) fair sign sum and \(|t_i|\le k-1\) is fixed by the revealed arcs.

Uniformly in \(t_i\) for fixed \(k\), the conditional mean of \(U_i^2-1\) is \((t_i^2-(k-1))/m=O_k(n^{-1})\). The centered absolute value has the same bound: by symmetry,
$$
 \mathbf E|S_i+t|-\mathbf E|S_i|
   =\mathbf E (|t|-|S_i|)_+ .
$$
The right-hand side is \(O_k(n^{-1/2})\) by the binomial atom bound, hence \(O_k(n^{-1})\) after normalization. Centering at the full marginal mean rather than at \(\mathbf E|S_i|/\sqrt m\) costs only this same order, by averaging over the possible internal shifts. All fixed higher conditional moments are uniformly bounded, and the conditional second moment converges uniformly to \(v=\operatorname{Var}[a(|G|-\mathbf E|G|)+b(G^2-1)]\) for a standard normal \(G\). The ordinary sign-sum CLT and the uniform moments follow, for example, from its cosh moment-generating bound.

If \(j\) of the \(k\) vertices appear just once, conditional independence bounds the expectation of that indexed product by \(O_h(n^{-j})\). Their total contribution after moment normalization is \(O_h(n^{k-h/2-j})\), and \(2k\le h+j\). Thus any singleton kills the contribution. With no singletons, only pairs of occurrences can contribute to the limit; fewer than \(h/2\) distinct vertices contribute \(o(1)\). Every pair partition contributes \(v^{h/2}\), giving precisely the Gaussian moments. Gaussian moment determinacy and Cramér–Wold finish the joint CLT for sums of the two even readouts.

Finally \(\operatorname{Var}|G|=1-2/\pi\), \(\operatorname{Var}G^2=2\), and \(\operatorname{Cov}(|G|,G^2)=\sqrt{2/\pi}\). Apply the scale factors \(1/4\) and \(1/8\) from the centering identities. The even quota term vanishes in \(L^2\) at scale \(n\). Nemenyi's exceptional-event bound gives \(D=L\) with probability \(1-O(e^{-c\sqrt n})\); since both are polynomially bounded, replacing one by the other changes neither the weak limit nor the claimed centering. In fact the covariance matrix also gives the limit of the normalized covariance by the same \(L^2\) argument.
