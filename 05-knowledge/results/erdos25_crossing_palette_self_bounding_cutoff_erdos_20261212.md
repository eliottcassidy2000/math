# Erdős #25: the cutoff bound for arbitrary crossing palettes

**Proved, restricted.** A delayed row bank has an exponentially small activated fraction, uniformly at every cutoff, if every row requires \(k\) screens, each screen has bounded marked mass and a uniformly positive probability of being missed, and each marked residue \((p,a)\) is used by at most \(D\) screens. A prime may be used by arbitrarily many screens with arbitrarily crossing palettes. This removes the identical-or-disjoint palette condition in the [marked-overlap theorem](erdos25_residue_read_overlap_cutoff_erdos_20261212.md). The proof splits a Bonferroni majorant into the true hit indicator and a convex excess: only the excess is compared to independent residue coins.

## 1. Arithmetic side

A screen \(i\) assigns palettes \(E_{ip}\subseteq\mathbb Z/p\mathbb Z\) for a finite set of primes (absent palettes are empty). For each row and every screen there is a prime divisor \(p\) of its modulus with induced residue in \(E_{ip}\). Require
\[
 \#\{i:a\in E_{ip}\}\le D,\qquad
 \sum_p\theta_{ip}\le L,\qquad
 \prod_p(1-\theta_{ip})\ge\eta>0,\qquad \theta_{ip}=|E_{ip}|/p .
\]
These are a pointwise marked read bound and two one-screen bounds. There is no restriction on pairwise intersections. Rows may use additional factors or be incomplete. For [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) the moduli are distinct, and every hit is no earlier than its row's modulus; distinctness is not needed for the finite estimate.

Let \(S_i\) count matched primes \(p\le Y\), where \(Y\ge2\), and let \(A(X)\) count activated integers through \(X\). For positive odd \(R\) write
\[
 Q_R(s)=\sum_{\ell=1}^R(-1)^{\ell+1}\binom{s}{\ell}
        =I(s)+F_R(s),\quad
 I(s)=1_{s>0},\quad
 F_R(s)=\begin{cases}\binom{s-1}{R}&s>0,\\0&s=0.\end{cases}
\]
For a legal hit choose one witnessed prime for each screen. The distinct-prime product divides an active modulus, hence is \(\le X\). If \(Y^{b+1}>X\), at most \(b\) distinct chosen primes exceed \(Y\); they cover at most \(Db\) chosen witnesses since the actual residue at a prime reads at most \(D\) screens. At least \(\binom{k-Db}{j}\) sampled \(j\)-sets of screens therefore have all short witnesses, and the sum of products \(\prod_{i\in J}Q_R(S_i)\) pointwise majorizes that multiple of the activated indicator. When a product is expanded as a signed sum of CRT progressions, incompatible repeated primes give zero and compatible repeats collapse. There are at most \(\prod_{i\in J}(1+B_i)^R\) terms for \(B_i=\sum_{p\le Y}|E_{ip}|\), each costing at most one endpoint. In particular this term bound is at most \(Y^{2Rj}\), since \(1+\sum_{m=2}^{\lfloor Y\rfloor}m\le Y^2\). This is a bound on the original signed polynomial, not on the auxiliary probabilistic comparison below.

## 2. The true indicators: self-bounding under categorical Haar

For an arbitrary subcollection \(H\) of \(h\) screens let \(Z=\sum_{i\in H}I(S_i)\). Under actual Haar the independent coordinates are the entire residues at the primes. Let \(Z_{-p}\) count covered screens with prime \(p\) deleted. Pointwise,
\[
 0\le Z-Z_{-p}\le D,\qquad \sum_p(Z-Z_{-p})\le Z .
\]
Indeed, deleting a prime loses only screens it hits and that have no other hit. Each such screen is lost by at most one deletion. Thus \(Z/D\) is self-bounding in the usual \((1,0)\) sense, and \(\mathbb EZ\le (1-\eta)h\), since truncation does not lower the chance of missing a screen.

Use the Poisson upper mgf bound for self-bounding functions from [Boucheron, Lugosi and Massart](https://projecteuclid.org/journals/electronic-journal-of-probability/volume-14/issue-none/On-concentration-of-self-bounding-functions/10.1214/EJP.v14-690.full): for \(\lambda\ge0\), \(\log\mathbb E e^{\lambda Z/D}\le (\mathbb EZ/D)(e^\lambda-1)\). Markov at \(\lambda=\eta/2\) and \(e^\lambda-1\le\lambda+\lambda^2\) for \(0\le\lambda\le1\) give
\[
 \Pr(Z=h)\le \exp[-h\eta^2/(4D)]=:\alpha^h.
\]
This argument does not clone the indicator of a crossing palette. The apparent inequality from independently cloning *all* residue atoms can fail: one screen with palette \(\{0,1\}\bmod3\) has hit probability \(2/3\), while two independent coins of probability \(1/3\) give only \(5/9\).

## 3. The excess: convexity permits independent-atom comparison

The sequence \(F_R\) is nonnegative, increasing and discretely convex on nonnegative integers. Its initial zeros extend through \(s=R\); the remaining finite differences follow from Pascal (for \(R=1\) its successive increments are \(0,1,1,\ldots\)). Its square is also nonnegative, increasing and convex.

For a fixed subcollection \(B\), compare \(\mathbb E\prod_{i\in B}F_R(S_i)^2\) to a model with independent Bernoulli variables \(X_{pa}\) of probability \(1/p\), one per residue atom \((p,a)\). In this model the argument of a factor is \(S_i^*=\sum_{p\le Y}\sum_{a\in E_{ip}}X_{pa}\), which may count more than one atom per prime. To justify the replacement, freeze all other primes. Turning on a new atom at the chosen prime adds one to each factor's argument whose palette contains that atom. Every factor's multiplicative contribution is nondecreasing, and each factor's additive increment is nondecreasing in the set already turned on, by discrete convexity. More explicitly, the product increment can be telescoped in factor order; each summand is a changed factor's increment times nonnegative unchanged or updated factors. Each summand is nondecreasing in the already active set. The product \(G\) therefore satisfies
\[
 G(T)\ge G(\varnothing)+\sum_{a\in T}[G(\{a\})-G(\varnothing)].
\]
Its expectation under the independent coins is at least the right side averaged using each coin's marginal \(1/p\). That average is exactly the true categorical expectation at this prime, where precisely one residue occurs. Iterate over primes; the argument remains valid conditional on earlier replacements even when some arguments already exceed the number of primes. In particular this does not assert that \(\Pr(Z=h)\) increases under the replacement.

In the independent-atom model each variable is read by at most \(D\) factors. Product-space Hölder (integrate coordinates one at a time, with \(D\)-norms for the at most \(D\) affected factors) and \(\mathbb ES_i^*\le L\) give
\[
 \mathbb E\prod_{i\in B}F_R(S_i)^2
 \le \prod_{i\in B}\left(\mathbb E F_R(S_i^*)^{2D}\right)^{1/D}
 \le \omega^{2|B|},\quad
 \omega=\left(2^{-R}\exp[L(2^{2D+1}-1)]\right)^{1/(2D)} .
\]
For the last inequality, \(F_R(s)^{2D}\le 2^{2Ds}1_{s>R}\) and the mgf product bounds \(\mathbb E 2^{(2D+1)S_i^*}\) by \(\exp[L(2^{2D+1}-1)]\). Only the excess is charged this conservative moment cost.

On the actual categorical space expand \(\prod_{i\in J}(I_i+F_i)\), and for each subset \(B\subseteq J\) of excess factors apply Cauchy–Schwarz to its mixed term. Sections 2 and 3 then give
\[
 \mathbb E\prod_{i\in J} Q_R(S_i)
 \le\sum_{B\subseteq J}\alpha^{(|J|-|B|)/2}\omega^{|B|}
 =(\sqrt{\alpha}+\omega)^{|J|}.
\]
Take odd \(R\) with \(\omega<(1-\sqrt{\alpha})/2\), so \(\rho=\sqrt{\alpha}+\omega<1\). No small bound on an individual \(\theta_{ip}\) was needed beyond the uniform screen omission assumption.

## 4. All-cutoff result and crossing example

The arithmetic side yields, whenever \(1\le j\le k-Db\),
\[
 \frac{A(X)}{X}\le
 \frac{\binom{k}{j}}{\binom{k-Db}{j}}
       (\rho^j+Y^{2Rj}/X).
\]
Take \(j=\lfloor\epsilon k\rfloor\), \(0<\epsilon\le(1-\rho)/(2(4DR+1))\), \(Y=X^{1/(4Rj)}\), \(b=4Rj\) when \(j\ge1\). No activation is possible below \(2^{k/D}\); at or above it \(Y\ge2\). With \(d=(1+\rho)/2\), the detection ratio \(\binom{k-Db}{j}/\binom{k}{j}\ge d^j\). This proves
\[
     A(X)/X\le (\rho/d)^j+2^{-k/(2D)}d^{-j}=O_{D,L,\eta}(e^{-ck}).
\]
Absorb bounded \(k\) with \(j=0\) into the constant; the second term decays as \(j\le k/(4D)\). Summable bounds on finite blocks again give natural density equal to the unactivated Haar width, with arbitrary legal delays, by eventual periodicity of a finite prefix and uniform control of discarded blocks.

For a strict crossing example, let \(k\) be a multiple of three and all \(m>2k\) primes of \(P\) exceed \(10k\), with reciprocal sum in \([1,2]\). Use every prime in every screen. Group the screens into triples; assign each triple three distinct residue labels at each prime, disjoint from the other triples. The three palettes for that triple are the three two-element edges on its labels. They cross, every residue reads two screens, and every screen has mass at most 4 and omission at least \(e^{-8}\). Include every \(k\)-subset of primes as a modulus, once, assigning its \(i\)-th smallest prime a residue in screen \(i\)'s palette. To include genuinely macroscopic crossing fractions, at one prime replace the first triple's three labels by three disjoint residue blocks of size \(\lfloor p/8\rfloor\) drawn outside all other triples' labels, and use their pairwise unions. This adds at most \(1/4\) to a screen mass and multiplies omission by at least \(3/4\). Unmarked prime degree is \(k\) everywhere. Also a disjoint-support certificate cannot require two screens for this bank, since a support meeting every \(k\)-subset uses more than half the primes. This demonstrates structural strictness, not a claim that no unrelated density criterion applies to the example.

The remaining [#25](https://conjectures.io/problems/erdos25-erdos-25) difficulty is extracting enough screens with these mass, omission and marked-read bounds from arbitrary row families, or finding a different replacement for that requirement. This is not a proof of the unrestricted statement.

## Exact replay and archive draws

Use four screens and the prime list 3, 5, 7, 11, 13, indexed by \(i=0,1,2,3\) and \(l=0,\ldots,4\). Encode the palette as a bit mask on residues 0, 1, 2. For seeds \(a=0,\ldots,9\), take mask \((3,5,6,1,2,4,0)[(17a+i(2+l)+(l+3)^2+\lfloor a/2\rfloor il)\bmod7]\). Use \(Y=7,13\), \(R=1,3\) and each nonempty subset of screens. In all 40 parameter combinations at least two palettes cross. All 328 convexity checks (odd \(R\le15\) and inputs \(0\le s\le40\)) and 9,009,000 residue-by-residue deletion checks pass. Enumerating the 15,015 CRT residues and the independent residue-bit states gives 600 excess product comparisons (520 strict), 600 powered Hölder checks and 3,200 mixed Cauchy–Schwarz checks using exact integer denominators. Checking interval totals at \(X=30,115,650,2500\) adds 2,400 signed endpoint comparisons, all passing. These finite checks test the mechanisms, not the exponential-limit constants.

- [March tournament deletion profiles](https://github.com/eliottcassidy2000/math/commit/fec6827ee319f0af8cc78a874f874a70da780dcc) record which parents are unaffected by a given change. Here deleting a prime can only destroy uniquely supported screens, and that exact deletion count makes the observable self-bounding.
- [June convex-order occupancy reorientation](https://github.com/eliottcassidy2000/math/commit/432190a4f0b950d0ffa80089708d0cd9ad859c7a) separates a zero-occupancy observable from the available moment data. This suggested separating the true hit indicator, which is not convex, from the convex Bonferroni excess rather than replacing both at once.
- [October signed tournament palette audit](https://github.com/eliottcassidy2000/math/commit/10d937468860d8ab989ea3864108c9e7d052f823) distinguishes a signed marking action from its unlabelled selector. Here the atomic read cap belongs to a specific residue, and must not be replaced either by an unmarked prime cap or an artificial independent copy per screen.
