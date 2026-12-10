# Erdős #25: bounded prime bundles without any outside gcd budget

**Restricted density theorem.** Keep a finite prime core, with arbitrary core crossings. Outside it, partition the primes into disjoint bundles of at most \(b\) primes, for some fixed \(b\). If every rule uses only one outside bundle (or none), then its activated union has natural density equal to the unactivated Haar mass. There is **no** bound on shared-prime multiplicities, on how many rules belong to a bundle, or on compatible overlaps or projection widths within a bundle. In particular a rule can have any prime power outside a fixed core, with all residues arbitrary. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

The theorem also works for moving cores \(S_X\), allowing the disjoint outside bundles themselves to depend on \(X\) and imposing the support condition only on the rules active by \(X\), if
\[
 \sum_{p\in S_X}\log p=o\!\left(\frac{\log X}{\log\log X}\right)
\]
and every prime factor of every fixed rule eventually belongs to \(S_X\). The loss of a factor \(\log\log X\) in this sufficient bound is not claimed sharp. The overlap assumption differs from the [growing-core gcd-load theorem](erdos25_growing_prime_core_erdos_20261210.md); a separation example is below.

## 1. A finite board with vanishing counting error

The original moduli \(n_i\) are distinct. Rule \(i\) has residue \(a_i\bmod n_i\) and is activated at \(x\ge n_i\). Put \(n_i=d_im_i\), with \(d_i\) the full part on the chosen core. Set \(L=\log X\), \(T=(\log L)^4\), and cap core exponents by
\[
 e_p=\begin{cases}\max(1,\lceil 2\log T/\log p\rceil),&p\le T,\\1,&p>T.\end{cases}
 \qquad Q=\prod_{p\in S_X}p^{e_p}.
\]
Use \(S_X=S\) in the fixed-core case. The coordinatewise cutoff, rather than a common cutoff on the product, gives \(\log Q\le \sum_{p\in S_X}\log p+O(T\log T)=o(L/\log L)\). For every fixed core prime the precision tends to infinity.

We need two bounds on reciprocal mass. For the core primes,
\(\prod_{p\in S_X}(1-1/p)^{-1}=O(\log L)\): there are at most \(O(L)\) selected primes, the factors at \(p>L^2\) have bounded product, and the Euler-product upper bound up to \(L^2\) is \(O(\log L)\). The latter elementary bound follows by comparing with \(\zeta(1+1/\log(L^2))\) using \(\sum_{p\le t}\log p/p\ll\log t\). The core parts failing \(d\mid Q\) therefore have total reciprocal weight at most
\[
 O(\log L)\sum_{p\in S_X}p^{-e_p-1}=O(\log L/T).
\]
For the outside parts, in a bundle with smallest prime \(p_0\), the sum of \(m^{-\sigma}\) over composites supported on that bundle is at most
\[
 \sum_{\nu\ge2}\binom{\nu+b-1}{b-1}p_0^{-\nu\sigma}\ll_b p_0^{-2\sigma}
 \qquad(\sigma=3/4).
\]
The minima of the nonempty bundles are distinct, so these sums together are \(O_b(1)\), uniformly in the chosen partition. This also bounds composite reciprocal weight above \(Y\) by \(O_b(Y^{-1/4})\). Including \(m=1\) and all primes up to \(X\), the total possible outside reciprocal weight is \(O_b(\log L)\). By distinctness of the full moduli, discarding every active rule with \(d_i\nmid Q\) costs \(O_b((\log L)^2/T)=o(1)\) in summed reciprocal full moduli.

Let \(c_L=2+L/\log 2\), let \(R=(b+2)\log Q+(b^2+4)\log(3c_L)\), and keep only \(n_i\le N=Xe^{-2R}\) in addition to \(d_i\mid Q\). Then \(R=o(L/\log L)\). The other discarded rules have \(m_i\ge Y=N/Q\). The outside reciprocal sum from these large composites is \(O_b(Y^{-1/4})\). The prime reciprocal sum from \([Y,X]\) is \(O((R+\log Q+1)/(L-2R-\log Q))\), by dyadic summation of the usual elementary upper bound for primes. Multiply by the core Euler product \(O(\log L)\): the result is \(o(1)\). The actual normalized activated count of all discarded rules is at most their reciprocal sum; \(x\ge n_i\) forbids their first canonical slot. All constants here were independent of the placements of the residue classes.

## 2. Compress the union before applying the independent fiber argument

Fix a core residue \(z\bmod Q\). In an outside bundle \(P\), let \(U_{P,X}(z)\) be the **union** of the outside boxes of the kept rules with this bundle and that core residue. Write \(h_{P,X}(z)=\mu_P(U_{P,X}(z))\). Core-only rules are a deterministic flag \(h_{0,X}\in\{0,1\}\). On each core fiber the different bundle events are independent. Thus with
\[
 \lambda_X(z)=h_{0,X}(z)+\sum_P h_{P,X}(z),
\]
conditional coverage by kept rules is at least \(\lambda_X/(1+\lambda_X)\); on \(\lambda_X>H\) the uncovered mass is at most \(e^{-H}\). To see this, if the flag is on, coverage is one; otherwise use \(1-\prod_P(1-h_{P,X})\ge1-e^{-\lambda_X}\). Contrast this with summing the reciprocal masses of the **rules** within a bundle, which can be arbitrarily larger than its union mass and cannot be used here.

The integer count of one such union, or its difference with the union from a fixed prefix of the same bundle, has a uniform periodic approximation even when the lcm of all the outside rules is huge. Here is the necessary finite compression. If a bundle has \(r\) kept rules, its \(p\)-coordinate cylinders form a laminar tree of at most \(r+1\) nodes including the root. Atoms of its Boolean algebra are a node cylinder minus its disjoint child cylinders. The atom indicators altogether have at most \(2r+1\) signed cylinder terms (each nonroot node appears positively once and negatively at most once). A Boolean combination of the boxes in the bundle is constant on each product atom. Multiply the atom formulas and sum the selected product atoms, obtaining at most \((2r+1)^b\) signed simple cylinders by CRT. This applies to both the union and the prefix-subtracted union; all fixed prefix rules are kept for sufficiently large \(X\). Each signed simple cylinder, intersected with the fixed core residue, has counting discrepancy at most one.

A nonempty outside bundle has \(r\le Q c_L^b\): there are at most \(Q\) possible \(d\mid Q\), and at most \(c_L^b\) choices of its outside exponents. Also the number of nonempty rule bundles is at most \(N\) by distinctness of \(n_i\). We may therefore sum counting errors for arbitrary selections of core residues, and for every bundle at once, at cost at most
\[
 O_b\big(QN(3Q c_L^b)^b\big)=o(X)
\]
by the choice of \(R\). Counting the deterministic core-only flag costs at most another \(Q=o(X)\). Activation may only remove hits from the sets used in these upper bounds.

## 3. Low load and the density conclusion

Write \(U\) for the unactivated Haar union and \(U_J\) for a fixed finite prefix. On the core event \(V_X=\{\lambda_X>H\}\), \(\mu(V_X\setminus U)\le e^{-H}\). Integer hits in \(U_J\cup V_X\) are bounded by that whole periodic set: the period divides \(Q\) times a fixed prefix lcm, and its count divided by \(X\) is at most \(\mu(U)+e^{-H}+o(1)\).

For a **fixed core and fixed outside partition**, outside \(U_J\) each remaining hit belongs to some bundle event minus that bundle's own prefix union. Count these differences on core residues outside \(V_X\), using Section 2, then sum over bundles. The normalized remaining count is at most
\[
 o(1)+\int 1_{\{\lambda_X\le H\}}(\lambda_X-\lambda_J)\,d\mu_S,
\]
where \(\lambda_J\) is the union-load from just the prefix, with the same deterministic flag convention. Every fixed prefix is kept for all sufficiently large \(X\), since \(Q\) eventually contains each fixed core part and \(N\to\infty\). Thus \(\lambda_X\to\lambda=\sum_P\mu_P(U_P(z))\) plus the core flag, and \(\lambda_X\le\lambda\) at every cutoff. Nesting the retained sets is not needed. The integral tends to zero first as \(X\to\infty\) and then as \(J\to\infty\) by dominated convergence: the integrand is bounded by \(H\), tends to zero where \(\lambda>H\), and tends to \(\lambda-\lambda_J\) where \(\lambda\le H\).

For a **moving core**, there is no monotonicity assumption on \(\lambda_X\). Instead \(U_J\) eventually depends only on the core residue modulo \(Q\), by eventual inclusion of every prefix prime factor and enough precision. On a core fiber outside \(U_J\) with \(\lambda_X\le H\), the conditional union bound from Section 2 gives
\[
 \lambda_X\le(1+H)\mu(U\setminus U_J\mid z).
\]
Count all kept bundle unions on these residues and sum, using Section 2. The normalized remaining count is at most \(o(1)+(1+H)\mu(U\setminus U_J)\). Thus in either case, after \(X\to\infty\) and \(J\to\infty\), upper excess is at most \(e^{-H}\). Let \(H\to\infty\); the lower bound is periodicity of every finite prefix. The same proof split at \(H=1\) with no prefix gives the uniform cutoff \(\alpha_X\le 2\mu(U)+o(1)\), since \(\min(1,\lambda_X)\le2\mu(U\mid z)\).

## 4. Separation and the next question

Take all moduli \(2^e p\), \(e\ge1\), \(p\) odd prime, with any residues. A single core prime \(2\) and singleton outside bundles suffice. Any fixed core containing \(2\) leaves some outside \(p\) with infinite logarithmic overlap load. Nor can an admissibly small moving core restore a uniform active logarithmic budget: once \(2\) is included, every outside \(p\le\sqrt X\) appears in at least \(\lfloor (\log X)/(2\log 2)\rfloor\) active rules with outside part exactly \(p\), and hence the first such rule has a normalized load tending to infinity. One would have to put all of these primes in the core. Thus the absence of a gcd-load condition is genuine, not a way of verifying that condition.

The bottleneck is now outside rules that link **different** small bundles. A next step is to quantify the cost of those linking rules, separating conditional connectivity from whether the linked union still has a short signed-cylinder expansion. No such control is available here for arbitrary moduli.


## 5. Two extensions

**A bounded number of overlapping layers.** Allow \(c\) outside partitions, each into bundles of at most \(b\) primes, and assign each active rule to one layer in which its outside support lies in a single bundle. Both the fixed and moving results hold for any fixed \(c\). The set of possible outside parts is a union of at most \(c\) sets of the kind counted in Section 1, so all deletion estimates acquire only a factor \(c\). Compress separately inside each labeled bundle as before, and let \(\lambda_{X,j}\) be the union-load in layer \(j\) (put the deterministic core flag in one layer). On \(\sum_j\lambda_{X,j}>H\), some layer has load \(>H/c\), so the missed Haar mass is at most \(e^{-H/c}\); no independence between layers is needed. On a low-load core fiber the coverage probability of the whole union is at least \(\lambda_{X,j}/(1+\lambda_{X,j})\) for every layer, giving \(\sum_j\lambda_{X,j}\le(c+H)\mu(U\mid z)\). This supplies the moving-core proof outside \(U_J\), and for fixed labels the same finite-prefix subtraction and convergence apply. In particular, with outside supports of size at most \(b\) and each prime in a bounded number of *distinct support sets*, greedy coloring of the intersecting supports gives finitely many such layers. Reusing a support arbitrarily many times in the rule list does not affect that coloring.

**Summably many mixed outside parts.** For a fixed core \(S\), one may add arbitrary linking rules if the distinct outside parts \(m\) of all the extra rules have \(\sum_m1/m<\infty\). Indeed the whole set with a given \(m\) has total reciprocal full-modulus mass at most \(m^{-1}\prod_{p\in S}(1-1/p)^{-1}\). Drop the extra rules outside a finite list of \(m\)'s at arbitrarily small counting and Haar cost, then move the primes of the finite list into the core. The old bundles only shrink after doing this and the kept extra rules become core-only. As an example, a fixed outside partition may have arbitrarily large or even infinite bundles if \(\sum_P(\sum_{p\in P}1/p)^2<\infty\): the reciprocal mass of integers in a bundle with at least two distinct prime factors is \(O(t_P^2)\) for \(t_P=\sum_{p\in P}1/p\le1/4\), by bounding its Euler product and charging a pair of distinct primes. The finitely many larger \(t_P\)'s have finite mixed mass by convergence of their own Euler products. Now treat all mixed parts as the summable extras to the singleton bundles.
