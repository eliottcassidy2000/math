# The fair-copy control after optimization: exact small-copy costs and a Gaussian limit

Hardy's [direct-conflict baseline](https://github.com/eliottcassidy2000/abstract-structures/blob/d5e2740b3130afbbac8d21a24f9795fc9f1ac471/cards/marked-ray-escape/gilbreath-copy-direct-frustration-fair-control.md) computes the price before repairs. Here the repair is optimized on one common board. This is an iid fair-sign **control**, not a claim about the distribution of prime signs or the integer wall.

Take \(m\) even copies of \(B\) columns, filled with independent fair signs \(\sigma_{ri}\in\{-1,1\}\). Set \(H_i=\sum_r\sigma_{ri}\) and \(J_i=\sum_r\sigma_{ri}\sigma_{r,i+1}\). One corrected spin \(x_i\) is used in every copy. At sign and gap prices \(a,b>0\), define excess as the optimal joint price minus the sum of the separate sign and gap optima. Initially use free endpoints and no repetition seam. Then the expected excess per column has a limit \(E_m(a,b)\) as \(B\to\infty\). At unit prices,
\[
 E_2(1,1)=0,\qquad E_4(1,1)=\frac3{31},\qquad
 E_8(1,1)=\frac{35947610253979570498905}{128308856426239676966272}.
\]
These are per column **before** division by \(\sqrt m\). In particular the fair eighth-cut control predicts about 36,722 excess units on 131,072 columns, versus the actual no-twist [37,212 in the million-prime replay](https://github.com/eliottcassidy2000/math/commit/c0c3467067b7ac167516b41a3202939aef2f07b3). The comparison alone is not a test of prime independence.

As \(m\to\infty\),
\[
 \frac{E_m(a,b)}{\sqrt m}
 =\frac{(a+b)\sqrt{2/\pi}-\mathbb E\max(|D|,b|Z|)}2
   +O_{a,b}(m^{-1/10}),
\]
where \(Z\) is standard normal, fresh and independent, and \(D\) is the unique stationary law of
\[
 D_{\rm new}\ \stackrel{\mathrm{law}}=\ aG+
     \operatorname{clip}(D,-b|Z|,b|Z|),
 \qquad G,Z\text{ independent standard normals}.
\]
An illustrative seeded floating-point run puts the equal-price limiting excess near \(0.177\); it is not a rigorous decimal certificate. The limiting excess is strictly positive: even on disjoint two-site pieces, a conflicting edge costs at least \(\min(a|G_1|,a|G_2|,b|Z|)\), and its conflict sign is fair and independent of the absolute prices.

## 1. The optimized chain and small-copy exact calculation

At free ends any preferred edge pattern is satisfiable separately, so the exact excess is
\[
\frac12\left(a\sum_i|H_i|+b\sum_i|J_i|
 -\max_{x_i=\pm1}\big(a\sum_i H_ix_i+b\sum_iJ_i x_i x_{i+1}\big)\right).
\]
For the max recursion let \(M\) be the mean of the two boundary-spin optimums, \(D\) half their difference. Adding the next column \(H'\) through edge \(J\) updates
\[
 M'=M+\max(|D|,b|J|),\qquad
 D'=a H'+\operatorname{sgn}(J)\operatorname{clip}(D,-b|J|,b|J|).
\]
The last correction \(|D|\) in the maximum is bounded in expectation by \(a\mathbb E|H'|+b\mathbb E|J|\), and does not affect the per-column limit.

At unit prices use the finite state of positive sign count \(h=(m+H)/2\) and integer \(D\) of magnitude at most \(2m\). Given \(h\), draw independent \(X\sim{\rm Bin}(h,1/2)\), \(Y\sim{\rm Bin}(m-h,1/2)\). Then \(h'=X+Y\), \(J=2(X-Y)-(2h-m)\); apply the preceding update and record the increment of \(M\). This is a finite rational transition matrix. To couple any two states, first use the same next physical column in both chains, making their current sign columns identical. Subsequently an edge with \(J=0\) regenerates \(D\) simultaneously in both chains; the probability of this event at each step, conditional on the current column and all preceding ones, is \(\binom{m}{m/2}/2^m>0\). This ensures uniqueness of stationarity and convergence; the same coupling applies for any real \(a,b\). Hence for unit prices \(E_m(1,1)=\mathbb E|H|-\frac12\mathbb E_{\rm stat}\max(|D|,|J|)\).

For an exact replay, enumerate reachable states starting from \((h,2h-m)\) for \(0\le h\le m\). For each \(x=0,\ldots,h\) and \(y=0,\ldots,m-h\), add the integer weight \(\binom h x\binom{m-h}y\) to the indicated transition and to its reward multiplied by \(\max(|D|,|J|)\). Use exact fractions to solve \((W^\mathsf{T}-2^m I)\pi=0,\ \sum\pi=1\), then take \(\pi\)-weighted rewards divided by \(2^m\). The numbers of reachable states are 5, 17, 63 for \(m=2,4,8\); exact integer elimination gives the displayed fractions. The chain uses the joint field and edge state, not independent finite-\(m\) marginals.

## 2. Uniform block comparison

On a fixed length-\(\ell\) interval, attach fields \(H_i/\sqrt m\) and couplings \(J_i/\sqrt m\) into one vector. It is the normalized sum of \(m\) independent row vectors. Within each row, the coordinate functions are distinct nonempty sign monomials, so the covariance matrix is the identity, even though they are not mutually independent. Replace rows one by one by independent standard Gaussian vectors. For the maximum normalized energy on \(\ell\) sites use the smooth maximum \(\beta^{-1}\log\sum_x\exp(\beta\,\mathrm{energy}_x)\). Its error is at most \(\ell\log2/\beta\). The third derivative along a row increment is at most \(C_{a,b}\beta^2\) times the cube of that row's \(\ell^1\)-norm, by differentiating into a centered third moment of the linear form in the Gibbs weights. In each Lindeberg step the constant, first and second terms cancel, and the expected cubed \(\ell^1\)-norm is \(O(\ell^3)\) for both types of row. Summing the \(m\) remainders at scale \(1/\sqrt m\) gives the normalized *per-site* energy discrepancy
\[
 O_{a,b}\left(\frac1\beta+\frac{\beta^2\ell^2}{\sqrt m}\right).
\]
Partitioning a long chain into disjoint \(\ell\)-blocks changes its optimum by at most the sum of the absolute deleted couplings. Its normalized expectation per site is \(O_b(1/\ell)\), before and after the Gaussian replacement. The separate local floors converge at least as fast: for even \(m\), \(\mathbb E|H|=m\,\binom{m}{m/2}/2^m\), and \(J\) has that same marginal. Choosing \(\ell\asymp m^{1/10}\) and \(\beta=\ell\) yields the rate. This avoids interchanging a fixed-dimensional central limit theorem with an infinite optimum.

## 3. Gaussian stationary chain and finite windows

The Gaussian edge signs are independent of their magnitudes and of all fields. Gauge them away by multiplying each spin by the product of earlier edge signs. The new independent symmetric Gaussian fields have the same law and the couplings become \(b|Z|\). The max recursion is now the displayed clipped Gaussian chain. For uniqueness, couple two copies with the same draws. An edge with \(b|Z|\le b\), followed in that same update by a field \(aG>2b\), leaves both states above \(b\); at the next edge with \(b|Z|\le b\) they exactly coalesce. This has positive probability independent of the input states, gives geometric coupling, and every updated magnitude is bounded by \(|aG|+b|Z|\). The stationary formula follows after averaging the center increments.

Changing one physical fair sign changes the joint optimum and the separate floors by at most \(a+2b\) each, since one unary and at most two edges are affected. Bounded differences thus gives tails \(2\exp(-c_{a,b}B\epsilon^2)\) at scale \(B\sqrt m\), uniform in \(m\). A pinned first bit or the actual wrap seams changes the expected energy and separate floors only by \(O_{a,b}(\sqrt m)\) in total: flip the pinned spin if needed, and the seam sum is a sum of \(m-1\) independent products on distinct physical signs for \(B\ge2\). Its expected absolute value is \(O(\sqrt m)\). A fixed alternating twist preserves the iid law, and comparing both twists costs only the ordinary two-event concentration bound. Therefore the large-\(m\), large-\(B\) control also applies to the repeated-block model with endpoints, with no assumption about the relative growth of \(m\) and \(B\).

## Archive transfers

- [Crease-bank Gaussian bridge](../05-knowledge/results/kaczynski_gilbreath_crease_bank_gaussian_bridge_20261214.md): preserve the coupling until after the limiting Gaussian calculation.
- [Two scales of Erdős–Straus row overlap](../05-knowledge/results/kaczynski_erdos_straus_two_scale_overlap_gaussians_20261214.md): choose an orthogonal family of score modes before applying a normal approximation rather than assuming every statistic independent.
- [Selberg heat-moment blind spot](../05-knowledge/results/ramanujan_selberg_heat_moment_sharp_chebyshev_blind_spot_20261212.md): finite moments of a pre-optimization score are not an optimized energy; the smooth maximum is used here with a controlled temperature and boundary error.
