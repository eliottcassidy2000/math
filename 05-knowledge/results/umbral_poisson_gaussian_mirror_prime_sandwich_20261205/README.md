# Powers of two, the Poisson limit, and two ways to build unit directions

## The umbral step and the exact failure of the square rule under rare choices

The independent-option enumerator is \((1+t)^r=\sum_k(r)_k t^k/k!\), using the falling factorial basis. At \(t=1\) this is \(2^r\). At \(t=\lambda/r\) the normalized factorials tend to 1 for fixed \(k\) and the product tends to \(e^\lambda\). These are two specializations of the same counting rule, not a change from binary to a continuum of base digits.

On the actual mirror construction, allow the two bits at the \(j\)-th pair to be independent with a common bias \(p_j\), possibly varying with the pair. Use the same balanced-ternary difference address, so mark zero means every difference is zero. The local Fourier factor is
\[
|1-p_j+p_j e^{it}|^2.
\]
Its arithmetic mean is \(a_j=p_j^2+(1-p_j)^2\); its geometric mean is \(g_j=\max(p_j,1-p_j)^2\), by factoring the linear polynomial on the circle. For the global characteristic function, the arithmetic mean is \(\prod a_j\) by injectivity at zero, and the geometric mean \(\prod g_j\) by additivity of log. If \(s=\min(p_j,1-p_j)\), then \(\sqrt{g_j}-a_j=(1-s)-(1-2s+2s^2)=s(1-2s)\). Therefore
\[
\mathrm{AM}^2\le\mathrm{GM}\le\mathrm{AM},
\]
and the **square law** \(\mathrm{GM}=\mathrm{AM}^2\) holds exactly when each pair is fair or deterministic. All-fair recovers \((2^{-r},4^{-r})\) and the [prime-sandwich square lift](https://github.com/eliottcassidy2000/math/commit/2a57a4194a7df1eb497ac0728ae77d5131a71e82).

By contrast, with \(p_j=\lambda/(2r)\), the mismatch count is binomial with probabilities \(2p_j(1-p_j)\sim\lambda/r\), and tends to a Poisson law of mean \(\lambda\) (by its generating function). Both global means tend to \(e^{-\lambda}\), not \(e^{-\lambda}\) and \(e^{-2\lambda}\); \(\log(\mathrm{AM}/\mathrm{GM})=\lambda^2/(4r)+O_\lambda(r^{-2})\). This precisely separates the two limits. The triangle inequality still says that averaging unit phases contracts the modulus, with equality only when their phases agree. The fair symmetry of the local bits, not this inequality alone, is what gave the square relation. These are biased weights on the marked line model, not a change in the number of physical tournament tilings.

## Exact Gaussian model of the whole blue/black packet

Choose \(r\) distinct rational primes \(p_j\equiv1\bmod4\) with Gaussian factors \(p_j=\pi_j\bar\pi_j\), and put \(N=\prod_j p_j\). The unit complex direction
\[
U_\epsilon=N^{-1/2}\prod_j\pi_j^{\epsilon_j}\bar\pi_j^{1-\epsilon_j},
\qquad \epsilon\in\{0,1\}^r,
\]
has \(2^r\) possible values. Take two independent choices. Their ratio is
\(\prod_j(\pi_j/\bar\pi_j)^{\epsilon_j-\epsilon'_j}\). By unique factorization in the Euclidean Gaussian ring, the ratio determines the entire signed difference vector. Hence there are \(4^r\) ordered choices but exactly \(3^r\) ratio directions, and a direction with \(z\) zero coordinates has multiplicity \(2^z\). Identity rotation is exactly the blue packet; a nonzero difference vector is a black mark. This is the same local multiplicity law as the [balanced-ternary metagraph phase chart](https://github.com/eliottcassidy2000/math/commit/41f16cbeb2be2100bd6a1aeac81815919773a395), not a claim about how the physical metagraph edges attach to classes.

An exact negative control matters: these rational unit-circle ratios alone have **no** unit distances between distinct members. If two complex numbers on the unit circle have distance one, their ratio has real part \(1/2\) and imaginary part \(\pm\sqrt3/2\), impossible for ratios in \(\mathbb Q(i)\). Adding the origin gives the spokes, not superlinear density. The [2026 Erdős unit-distance disproof](https://cdn.openai.com/pdf/74c24085-19b0-4534-9c90-465b8e29ad73/unit-distance-proof.pdf) uses many norm-one directions in suitable growing number fields and also builds additive point configurations where those directions recur. It is separate from [Hadwiger–Nelson coloring](https://arxiv.org/abs/1804.02385). Counting available directions and realizing many edges are different tasks.

## Goldbach and Lemoine as exact square-sum and unit-distance matchings

For weights \(c=1,2\), write \(N=p+cq\) for a prime pair. The exact norm identity is
\[
(p-cq)^2+4cpq=N^2.
\]
For Goldbach take unordered **distinct** primes, treating the diagonal \(p=q=N/2\) separately. For Lemoine take \(p\) odd (the target is odd) and \(q\) any prime. In either case the product entry \(4cpq\) is not a square, while the signed-difference entry is a square. In the Lemoine case when \(p=q\), the factor of 2 in \(8p^2\) still makes it nonsquare; when \(q=2\) the entry is \(16p\), also nonsquare. Given the two entries and \(N\), recover the unordered summands from sum and absolute difference; when \(c=2\) parity uniquely designates the odd summand as \(p\). Thus the square-sum edges at fixed \(N\) encode the representations injectively. They form a matching because a label \(a\) has only one partner \(N^2-a\). Place \((|p-cq|/N,0)\) and \((0,2\sqrt{cpq}/N)\); these positive-axis points realize exactly the matching as a planar unit-distance graph, since their norms lie in \((0,1)\), different cross contacts would contradict the unique complement, and same-axis distances are strictly less than one. This construction does not force monochromatic unit distances in a hard coloring or prove that any target has a representation. Compare the [prior distinct-packet Lemoine test](https://github.com/eliottcassidy2000/math/commit/33757b4de5b996ecf5c5cc6459a20fdf82f829ef) and [coefficient-rigidity boundary](https://github.com/eliottcassidy2000/math/commit/0d840312c8549c21d816c3f792410fb77b6983d2).

For the square lift's twin flanks \(p=m-1,q=m+1\), the same pair gives Goldbach at \(2m\) and, in the two orders, Lemoine at \(3m-1\) and \(3m+1\). The product of the flanks gives \(m^2-1\), so the arithmetic sandwich, geometric square lift, and all three additive targets use the very same packet. At \(m=4\) these are \(8,11,13\) and product 15. At \(m=8\), \((7,9)\) fails the prime packet test even though its multiplicative lift \(63\) exists and the numerical targets can have other representations. Neither a matching nor the existence of independently chosen Lemoine pairs is a substitute for a shared prime packet.
