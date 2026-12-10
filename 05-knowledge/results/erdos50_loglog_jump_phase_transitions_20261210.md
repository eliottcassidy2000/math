# Erdős #50 prime tail: a ladder of jump transitions at log-log height

Extend [Euler's slowly growing integer threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796927903630379) from powers of \(\log\log P\) to a fixed positive multiple of \(\log\log P\). Here the answer changes: depending on the height, the leading event can involve **more than one extra jump** above the integer threshold. This is a theorem for the independent Bernoulli tail, not the unconditioned #50 derivative question.

Let \(\lambda=1/\log P,\ \ell=\log\log P,\ Y=P T_P\), and let \(j\) be an integer with \(a\ell\le j\le C\ell\), for fixed \(0<a<C\). Define
\[
 W_t(j,P)=\frac{e^t\, t^{j+t}}{((j+t)!)^2}\lambda^{j+t}\qquad(t\ge1).
\]
For \(K\) sufficiently large in terms of \(C\), uniformly in \(j\),
\[
                 \Pr(Y>j)=(1+o(1))\sum_{t=1}^{K} W_t(j,P).
\]
The term \(W_t\) is the event of exactly \(j+t\) prime jumps of size greater than \(1/2\), with probability loss from still smaller jumps negligible in this contribution. In particular the \(t=1\) factorial prediction remains correct before the first transition \(j\sim \ell/\log2\). At \(j\sim c\ell\), away from transitions, the extra jump count \(t\) uniquely maximizes \(c\log t-t\). The transition between \(t\) and \(t+1\) is centered where
\[
 j\log(1+1/t)=\ell+2\log j-1-(t+1)\log(t+1)+t\log t+o(1).
\]
Throughout bounded distance of such a center both mechanisms are retained by the sum, with odds given by their ratio. For the first switch the odds of two extra jumps versus one are \((1+o(1))4e\,2^j/((j+2)^2\log P)\). The integer lattice in \(j\) remains visible; moving up one step multiplies these odds asymptotically by two.

## Remove genuinely small jumps

Set \(\eta=e^{-4\ell}\). Let \(R\) be the sum of jumps at most \(\eta\), and call the others active. Weighted prime partial summation gives \(E R\ll\lambda\eta\), and \(\log E e^{R/\eta}\ll\lambda\) by convexity on individual normalized jumps in \([0,1]\). Thus \(E R^j\ll j!\lambda\eta^j\) uniformly in \(j\), by expanding \(e^{R/\eta}-1\). The event \(R>\sqrt\eta\) costs \(O(e^{-1/\sqrt\eta})\), negligible against all the displayed terms; at most \(j-1\) active jumps cannot qualify outside that event. Exactly \(j\) active jumps require every jump to be within \(R+O(j/P)\) of the top endpoint. The endpoint intensity of such a cap of width \(v\) is \(\ll \lambda(v+\epsilon_P)\) with \(\epsilon_P=e^{-\ell^3}\), from the strong PNT (as in [Platt–Trudgian](https://arxiv.org/abs/1809.03134)). Conditional on \(R\le\sqrt\eta\), upper-bound the unordered selection count by the \(j\)-th power of the cap intensity divided by \(j!\). Averaging gives \(O(C_0^j\lambda^{j+1}\eta^j)+O((C_0\lambda\epsilon_P)^j/j!)\) for an absolute \(C_0\). Both are \(o(W_1)\) in the stated range.

It remains to count \(n=j+t\) active jumps. Their total intensity is \(O(\lambda\ell)\); the probability of any particular active subset is its product of Bernoulli weights times \(1+O(\lambda\ell+n/P)\), including the probability of no other active jumps. Independent intensity products over ordered tuples, divided by \(n!\), make an error bounded by a polynomial in \(n\) times \(P^{-1}(O(\lambda\ell))^{n-1}\), by excluding repeated prime indices. The PNT replaces intensity on \([\eta,1]\) by \(\lambda\,du/u\) for the joint integral, squeezing the threshold by \(O(\sqrt\eta)\). For detail, bin the interval at width \(e^{-\ell^3}\). The quantitative PNT and partial summation on each bin give absolute error superexponentially small in \(\ell\), even at \(\eta\), while there are only \(e^{O(\ell^3)}\) bins. The replacement error of the product is bounded by the summed bin error times a product of total intensity bounds and the number of marginal replacements. The rounding error in sums of \(O(\ell+\log\ell)\) jumps is absorbed in the threshold squeeze. The continuous limiting density at the upper endpoint has no singularity, and the \(O(1/P)\) shift in the maximum jump is also absorbed. These errors beat \(W_1=\exp(-O_C(\ell^2))\).

## Fixed extra-jump strata and uniform control of the rest

In deficiency coordinates \(v_i=1-u_i\), the condition is \(\sum v_i\le t+O(\sqrt\eta)\). For a fixed \(t\), on the part \(u_i\ge1/2\) for all \(i\), the uniform simplex at budget \(t+O(\sqrt\eta)\) has \(\sum v_i=t+o_{\mathbb P}(1)\) and \(\max v_i=o_{\mathbb P}(1)\); its omitted part has exponentially small relative volume. Thus the density \(\prod (1-v_i)^{-1}\) tends to \(e^t\) in probability and is bounded by \(e^{2t+o(1)}\) on that part. The volume itself is \((1+o(1))t^n/n!\). This yields \(W_t\) after the ordering factor.

If \(b\) of the jumps have \(u_i<1/2\), they consume budget at least \(b/2\), so \(b\le 2t+1\). The contribution to the integral before the factor \(1/n!\) is bounded by
\[
 \binom nb(4\ell)^b e^{2t+O(1)}
           \frac{(t+O(\sqrt\eta)-b/2)_+^{\,n-b}}{(n-b)!}.
\]
For fixed \(t,b\ge1\) this is exponentially smaller in \(j\) than the main simplex term even after the polynomial factors in \(\ell\). Thus the interpretation by \(j+t\) jumps above \(1/2\) is valid (the unconditioned smaller jumps already summed into the overall law, with no additional count cost at leading order).

For \(K<t\le B\log\ell\), use the same bound, now replacing the remaining budget by \(t+O(\sqrt\eta)\) and summing the \(b=O(t)\) polynomial factors. The ratio to \(W_1\) is at most
\[
 \exp\big(-(t-1)\ell+(j+t)\log(t+O(\sqrt\eta))+O(t\log\ell)\big).
\]
Take \(K=K(C)\) large enough that \(C\log(t+1)<(t-1)/2\) for every \(t>K\); then this range sums to \(o(1)\). Beyond \(t=B\log\ell\), the unconditional bound on the number of active jumps is enough. Comparing \((C_1\lambda\ell)^{j+t}/(j+t)!\) to \(W_1\) costs at most \(-(t-1)\ell+(2C+o(1))\ell\log\ell\) on the logarithmic scale at the first such \(t\), and subsequent terms decrease geometrically. Choose \(B>2C+3\). This proves the finite-stratum sum. Finally \(W_{t+1}/W_t=\lambda e(t+1)^{j+t+1}/[t^{j+t}(j+t+1)^2]\), giving the transition locations. The strict concavity of \(c\log t-t\) ensures only adjacent strata can tie.
