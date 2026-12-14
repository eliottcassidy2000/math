# A randomized forecast bank below the deterministic Gilbreath exponent

In the fair-parity cap-two iid model, with divided-bit parameter q in (0,1) other than 1/2, put q*=min(q,1−q), K=2−q*/(1−q*), and A=2/(3−log₂ K). At **any known cut**, all conditional future laws can be approximated uniformly to total-variation error ε by history-dependent mixtures of
```
d ≤ polylog(1/ε) ε^(−A)
```
shared forecast laws. Since A<1 this beats the [deterministic state count](https://github.com/eliottcassidy2000/math/commit/6e24b7890ecc16780e9ba74c22de0a10573f78d4). At q=1/4, K=5/3 and A=0.883769…, so the [lower bound 0.609526…](https://github.com/eliottcassidy2000/math/commit/33dd8733cf57bcc8e9de558085e97a7f566cfd4d) and this upper bound bracket the mixed-state exponent. The bank is allowed to depend on the cut and does not define a finite online updater or approximate generator. Nothing assumes iid prime gaps.

## Uniform simulation of a noisy binary block

Let P be the distribution of a single pair X,Y with X fair and Y=X XOR Bernoulli(q*). It is a mixture of product laws R_w, where W is fair and X,Y are independent BSC(a) outputs of W, a=(1−sqrt(1−2q*))/2. On j copies sample D independent uniform latent words w and mix the product laws R_w equally to obtain Q. Entrywise variances add, giving
```
E χ²(Q,P^⊗j) = (K^j−1)/D,
K = Σ_(x,y) E_W[R_W(x,y)^2]/P(x,y).
```
This follows by expanding E[Σ(Q−P)^2/P] and factoring each second moment across coordinates. The two equal-bit entries contribute 2(1−q*)−q*²/(1−q*); the two unequal-bit entries contribute q*, giving the claimed K. Complement Y for q>1/2.

By Cauchy–Schwarz there exists a bank with joint TV at most (1/2)sqrt(K^j/D). The uniform average row TV of Q_(Y|X) is at most twice that: replace Q's X marginal by the fair law, which costs its marginal TV and does not change its conditional rows. Each row of Q_(Y|X) is a mixture of the D state output laws using posterior weights Q(W|X=x). For D≥4K^j/δ², at least half of the input words have row TV at most δ.

There is a small exact way to turn that average statement into a uniform one. Translate the bank by applying the same bitwise XOR shift to both shores. A random shift makes any fixed x land on a good input word with probability at least 1/2. Using j+1 independent shifts, the union bound over all 2^j words gives probability at most 1/2 that any x is missed. Retain one such collection of shifts and allow each history to use a bank in which its row is good. The total bank size is O((j+1)K^j/δ²). There is also the trivial 2^j exact-state bank, so we can take the minimum. Translation here changes both shores and preserves the target channel; it does not average away the dependence on x.

## Combine the geometrically weighted strata

If the observed history already contains 1, the future is fair and needs one state. Otherwise its divided old tape is known. At any cut N, conditional on j further outputs before the first 1, the fresh divided bits are iid Bernoulli(q). The first j even outputs are a fixed triangular transform of them plus a deterministic vector from the old history. The transform is invertible because each newest bit enters with coefficient one. Decoding it therefore gives a noisy binary block with an input word determined by the history, whether or not every possible input word is reachable. Invert this decoding on the chosen bank outputs, append the 1 at position j, and append fresh iid fair bits after it. This tail is independent by the triangular parity rule.

Set L=ceil(log₂(2/ε)); the event that at least L further even outputs occur has mass 2^(-L)≤ε/2 and can be approximated with one arbitrary tail state. At each j<L, use the uniform block bank to accuracy δ_j=ε2^j/L (or the exact bank). Its error contributes 2^(-j-1)δ_j=ε/(2L). Mix over the geometric first-1 law, which is the same for every all-even history. This gives full-future TV at most ε.

Up to factors polynomial in L, the j-th bank has size bounded by the smaller of 2^j and 2^(2L−(2−log₂ K)j). The first grows and the second falls. At the crossing j=2L/(3−log₂ K) they agree, so even after summing over j the exponent is at most A. The improvement comes from allocating precision to the length of the visible gate, not from dropping the late information without charging its probability.
