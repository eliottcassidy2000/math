# One Poisson proof across terminal degrees and finite fields

Fix a prime power \(q\). Let the mark population \(S_n\subseteq\mathbb F_q^n\) have size \(q^{\Omega(n)}\) and every nontrivial additive Fourier coefficient of its uniform probability law at most \(q^{-\gamma n}\) in absolute value for some constant \(\gamma>0\). Both the full uniform ambient model and nonzero levels of nonsingular quadratic forms (including elliptic binary marks) qualify. For the quadratic claim, expand the level constraint by additive characters; each nonconstant quadratic sum after a linear twist has size \(q^{n/2}\) by squaring and summing over the polar pairing, and the level population has size asymptotic to \(q^{n-1}\).

Retain exactly \(M\) marks uniformly without replacement. A dual \(h\)-space is successful if none of the retained rows annihilate it. For any \(1\le h=o(n)\) with \(q^h>2\), let \(X_h\) count those spaces. If
\[
 \lambda_n={n\brack h}_q(1-q^{-h})^M\longrightarrow\lambda\in(0,\infty),
\]
then \(X_h\Rightarrow\mathrm{Poisson}(\lambda)\), also in total variation. The case \((q,h)=(2,1)\) is excluded. Thus \(h=1\) works in every larger residue field; the binary rank-one exception is exactly where the nonzero-block Fourier weight has absolute value one.

## The relation bound stays quantitative as \(h\) grows

For bounded \(h\), the [fixed-degree pruning proof](https://github.com/eliottcassidy2000/math/commit/331a8fc83a23da2ab7fee988fb1c660c4c025d15) works over \(\mathbb F_q\) with \(2\) replaced by \(q\): a uniform nonzero block has all nontrivial Fourier coefficients \(-1/(q^h-1)\), and \(x\mapsto\log(1+(q^x-1)/(q^h-1)^2)\) is strictly convex.

For growing \(h\), plant \(t\) fixed direct-sum readers, then take \(u\) minimally dependent new readers relative to their span, with \(u\) fixed. Write \(d\in[1,h]\) for the relation-space dimension, \(p=1-q^{-h}\), and \(a=q^h-1\). The same block expansion gives conditional probability per uniform row \(p^u C_D\). The projection of a relation onto each new block is injective, and no nonzero relation has weight one. If \(d<h\), its enhancement satisfies
\[
 \frac{h}{d}\frac{\log C_D}{-\log p}
 \le (1+o(1))\,\frac{h}{d}q^{d-h}\le \frac34
\]
for all large \(h\). A zero \(C_D\) gives an impossible event. The midpoint-free estimate is uniform in \(d\): \(q^d/d\) is nondecreasing on positive integers, and the last ratio at \(h-1\) tends to \(1/q\).

If \(d=h\), we need a genuine bound on how many weight-two relations there are. With \(u\ge3\) there are none. With \(u=2\), those relations have zero planted component and form the nonzero vectors of a proper linear subspace, since the two new spaces are distinct. With \(u=1\), the relation space maps injectively to the plant span, and the weight-two relations fall into \(t\) subspaces of the relation space with pairwise zero intersection. Each is proper, since the new reader is not a planted reader. At most one has dimension above \(h/2\), so their union has at most \(q^{h-1}+O_t(q^{h/2})\) elements. In all cases, higher weights contribute at most \(a^{-4}\) per relation on the positive side. It follows that \(\log C_D/(-\log p)\le 1/q+o(1)\). This proves the same strict \(3/4\) bound, now at \(d=h\).

For fixed \(t,u\), the proportion of candidate tuples with this deficit is \(q^{-d(n-O_{t,u}(h))}\): choose the first \(u-1\) spaces freely, the final \(d\)-intersection in their span and the plant span, then the final extension from the ambient quotient. Since \(M(-\log p)=h(n-h)\log q+O(1)\) by the Gaussian binomial product, the enhancement under \(M\) draws is at most \(q^{(3/4)d(n-h)+O(1)}\). Summing in \(d\) gives \(o(1)\) expected successful minimal relations.

The biased mark model makes no change to this conclusion. The tests above involve joint restrictions of rank at most \((t+u)h=o(n)\), whose distribution differs from uniform by \(q^{-\gamma n+o(n)}\) in total variation by Fourier inversion. For growing \(h\) the per-row joint nonzero event already has probability \(1-O_{t,u}(q^{-h})\), so this is also a relative error; for bounded \(h\) compare with the least nonzero probability on a restriction of bounded rank. Finally \(M=q^{o(n)}\), so the relative without-replacement and per-row errors over all draws vanish.

A conditional first-moment bound follows by taking one new reader (the direct ones contribute \(O(1)\)). Truncate the full successful family to bounded size in probability under any fixed planting, then rule out minimal relative dependencies using the estimate just proved. Greedy pruning now gives factorial moments \(\lambda^t\) and preserves the count with probability \(1-o(1)\), exactly as in the fixed-degree proof. This gives a common proof for the [growing binary window](https://github.com/eliottcassidy2000/math/commit/950b240de3b008c75f658c943669168992d97d7e), the fixed windows, and the larger-residue-field extension. No claim about non-random arithmetic marks is made.
