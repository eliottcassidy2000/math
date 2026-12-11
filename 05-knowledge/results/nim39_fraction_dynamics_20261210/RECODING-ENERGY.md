# Identical finite-edit classes can coexist with almost maximal plane energy

Let $Q$ be the native accelerated Collatz parity code. For a dyadic tree automorphism $F$ write $J_h^F(F^{-1}w)$ for the number of raw addresses differing finitely from $F^{-1}w$ whose outputs agree with $w$ above bit $h-1$, including the original address. Let $E_h(F)=2^h$ times the probability that $F_h$ preserves a uniform ordered XOR quadruple. The critical tilted class statistic uses $w$ with Bernoulli-$3/4$ digits. [Tilted class threshold](BIASED-CLASSES.md) · [Native energy forecast](RANDOM-TREE.md)

**PROVED.** There is a single dyadic isometry $F$ such that, for every parity address $w$ and every $h$,
$$
           J_h^F(F^{-1}w)=J_h^Q(Q^{-1}w),\qquad
           \liminf_{h\to\infty}\frac{\log_2 E_h(F)}h=0,\qquad
           \limsup_{h\to\infty}\frac{\log_2 E_h(F)}h=1 .
$$
Indeed the entire set of accessible parity addresses is identical pointwise in $w$. Thus even all tilted class laws at all widths and all biases, kept jointly as functions of the output itinerary, cannot imply a linear plane-energy law from this information alone. The forecast $E_h(Q)/h\to11/3$ concerns the specific arithmetic identification of raw Nim differences.

Partition the raw bit positions into consecutive finite blocks of lengths $b_j$, with endpoints $h_j=h_{j-1}+b_j$, $h_0=0$, and $h_{j-1}/h_j\to0$. On alternate blocks apply the finite permutation $Q_{b_j}^{-1}$ and on the others choose a dyadic permutation fixing zero as described below. Each choice acts only on bits in its own block, with one deterministic resulting tree automorphism $G$. Two raw addresses differ finitely exactly when their images under $G$ do. Consequently $F=Q\circ G$ has precisely the same accessible output sets as $Q$ after relabeling its input.

All block maps fix zero. At a block using the inverse parity code, if the first $h_{j-1}$ low bits are zero, then through width $h_j$ the map $F$ is the identity: $Q(2^Lz)=2^LQ(z)$, and the new block explicitly applies the inverse finite code. The event that all three independent inputs to the plane test belong to this cylinder has probability $2^{-3h_{j-1}}$, and it places their XOR in the same cylinder. Hence $E_{h_j}(F)\ge2^{h_j-3h_{j-1}}$; the general upper bound is $2^{h_j}$. For an individual prescribed finite width, one can likewise realize any specified dyadic permutation there by modifying only the first block, preserving every class law at every width.

For the other blocks, suppose $L$ bits have already been chosen. First sample a uniform random tree automorphism $G_b$ on the next $b$ bits, then normalize by the output XOR translation $G_b(0)$ so that the block fixes zero. This normalized map is uniform on the subgroup fixing zero. We justify below that the random-tree energy expectation used here is unchanged for composition with a fixed section, even with this normalization. Given a low triple passing the plane test, the four high sections are fixed dyadic isometries $F_i$ composed with the same block map. Mixed-plane Hölder and then Hölder over the random block bound the expected high survival by the geometric mean of the four individual expected survival probabilities. For a fixed $F_i$, the law of $F_i\circ G_b$ is uniform among tree automorphisms sending zero to $F_i(0)$. The energy is invariant under output XOR translations, which act transitively on the possible images of zero and preserve the uniform distribution between these cosets. Every such coset therefore has the unrestricted Haar-tree mean energy $3(b-1)+4/2^b$. The mixed bound applies even though the four compositions use the same sampled block. Thus some zero-fixing block has
$$
                  E_{L+b}(F)\le E_L(F)[3(b-1)+4/2^b].
$$
Take $b$ arbitrarily large relative to $L$ at each such step. For any prescribed $f(h)\to\infty$ one may also require $E_L(F)\le f(L+b)$, so the smaller-energy subsequence satisfies $E_h(F)\le3h f(h)$. Since $E_h\ge1$, this proves the liminf assertion. The alternating blocks retain the earlier limsup. [Mixed-section Hölder inequality](PARITY-ENERGY.md) · [Exact Haar-tree mean](RANDOM-TREE.md)

## The exact upper envelope for the squared finite kernel

Let $K_F(d,s)=\Pr[F(X)\oplus F(X\oplus d)=s]$ for positive finite masks and Haar $X$. Its column mass $\alpha_s$ is the probability that flipping $s$ in a Haar output can be realized by some finite raw edit. For every dyadic $G$ preserving the finite-tail relation in both directions, all these column masses are invariant under $Q\mapsto Q\circ G$. Indeed the decoded endpoints differ finitely for $G^{-1}Q^{-1}$ precisely when they did for $Q^{-1}$.

**PROVED.** In the extended nonnegative reals,
$$
 \sup_G \|K_{Q\circ G}\|_{\rm HS}^2=\sum_{s>0}\alpha_s^2 .
$$
The supremum is unchanged if $G$ is restricted to a permutation of a single finite starting block followed by the identity. Moreover, if the right side diverges, a **single** recoding by finite consecutive blocks has infinite squared norm. This yields a sufficient native Hilbert–Schmidt criterion and identifies its exact strength under recoding.

Every column has squared norm at most the square of its mass. Conversely fix $h$ and choose $G$ equal to $Q_h^{-1}$ on the starting block and the identity above it. Then $F_h$ is the identity. For $0<s<2^h$ every finite raw pair realizing output edit $s$ for $Q$ agrees above bit $h-1$ almost surely by the equal-section bucket theorem. The same remains true of its two preimages under $G$. The low raw difference for $F$ is now precisely its low output difference $s$. Hence $K_F(s,s)=\alpha_s$ and all other entries of that column vanish. Taking $h\to\infty$ proves the supremum. [Finite-section criterion and strict delay](EDIT-MASS.md)

For the single-recoding assertion choose the growing blocks inductively. With $L$ bits already fixed, on the cylinder of $L$ leading zero bits the new block of length $b$ again straightens the low $b$ bits of the remaining parity code. For each $0<s<2^b$,
$$
             K_F(2^Ls,2^Ls)\ge 2^{-L}\alpha_s .
$$
In fact on this cylinder the two canonical $b$-bit parity words are uniform $w,w\oplus s$. If they have the same count and endpoint, their futures agree for any shared high raw tail; later block permutations affect that common tail identically. These pairs have probability exactly $\alpha_s$ on the cylinder. Under divergence choose $b$ so $2^{-2L}\sum_{s<2^b,s>0}\alpha_s^2\ge1$. The diagonal indices used by different blocks have disjoint bit-length ranges, proving divergence. Further increasing block lengths preserves the energy obstruction. For the native code itself Hilbert–Schmidt convergence remains open.

The upper envelope is the fourth moment of a signed ternary transfer in a Hilbert space. Its critical tilted mean samples a single Walsh frequency. A native inverse-tree estimate localizes any failure of the sufficient criterion to simultaneous returns of two suffix count differences. [Ternary transfer and occupation criterion](TERNARY-WALSH.md)

## What the critical class statistic controls exactly

Fix $0<p<1$. For a code $F$ define $K_{p,F}(d,s)$ using $X=F^{-1}(w)$ for Bernoulli-$p$ output $w$, retaining positive finite masks on both sides. Its row sums are at most one and its column sums are $\alpha_{p,s}$ for all the recodings above. Therefore it is an $\ell^2$ contraction by the Schur bound. Write $P_h$ for projection to positive output masks $s<2^h$ (columns).

**PROVED.** For every $1\le q\le2$ and every $h$,
$$
     \sup_G\|K_{p,Q\circ G} P_h\|_{S_q}^{q}
                       =\sum_{0<s<2^h}\alpha_{p,s}^{q}.
$$
At $q=1$ the right side is exactly $\mathbb E_pJ_h-1$. Consequently the critical tilted mean is an extremal **trace norm** under raw recoding. All recodings have trace-class kernels when $p>3/4$. For every $0<p\le3/4$ there exists a single finite-block recoding whose kernel fails to be trace class, with exactly the same biased class field as the native code. This latter assertion concerns the worst recoding; it does not decide native nuclearity below the threshold.

Indeed for any finite set of columns form their Gram matrix. Its diagonal entries are the squared column norms, bounded by $\alpha_{p,s}^2$. Diagonalization writes each diagonal entry as a convex average of eigenvalues with doubly stochastic weights. Concavity of $x^{q/2}$ then bounds the sum of the eigenvalues' $q/2$ powers by the sum of the diagonals' $q/2$ powers. The block $Q_h^{-1}$ again concentrates every retained column at its own diagonal entry, for the biased word law too. Increasing finite projections proves the same extremal identity at infinite width, with value $+\infty$ allowed.

Under divergence of $\sum_s\alpha_{p,s}^q$, choose the successive inverse-code blocks as before. The zero-prefix event through the already chosen $L$ bits now has probability $(1-p)^L$. Given that prefix, the new parity word block remains independent Bernoulli-$p$. The same cylinder construction gives
$$
        K_{p,F}(2^Ls,2^Ls)\ge(1-p)^L\alpha_{p,s},\qquad 0<s<2^b .
$$
Take each new block so that the sum of the indicated diagonal $q$th powers exceeds one. For a Schatten-$q$ operator these powers on the full diagonal are summable: on finite compressions average conjugations by diagonal signs to isolate the diagonal and use convexity of the norm. The constructed kernel therefore fails to be in $S_q$. At $q=1$, the necessary divergence follows precisely up to and including $p=3/4$ from the class theorem, and above $3/4$ the native and recoded kernels even have summable entries. [Critical and subcritical first moments](BIASED-CLASSES.md)

### Endpoint regularity at $p=3/4$

**PROVED using the critical class tail.** At $p=3/4$, every allowed recoding, including the native code, satisfies
$$
         \sum_{i=1}^N s_i(K_{p,F})\le C\log(N+1)
$$
for its singular values in decreasing order. In particular every such kernel is compact and belongs to every Schatten $S_q$ with $q>1$, including the Hilbert–Schmidt class. Together with the non-trace-class example above this distinguishes the endpoint $S_1$ from all larger Schatten exponents. Here the bias is in the sampled parity itinerary; Hilbert–Schmidt membership at ordinary Haar bias $p=1/2$ remains open.

For a fixed sampled address the nonzero entries of its realized transition matrix consist of ones in distinct rows and columns, one for each admissible nonzero edit. At this bias it is a finite partial permutation of rank $J_\infty-1$. Averaging entrywise gives $K_{p,F}$. Every finite compression therefore has sum of its top $N$ singular values at most $\mathbb E\min(N,J_\infty-1)$ by convexity of the Ky Fan norm. The critical tail $\Pr(J_\infty>z)\le C/z$ bounds this expectation by $C'\log(N+1)$. Compactness also follows directly by integrating the random finite-rank matrices in operator norm: their norms are at most one, and the countable set of finite partial permutations is measurable and separable. The finite-compression bound passes to the compact limit. The same rank argument gives $\|K_{p,F}\|_{S_q}\le\mathbb E(J_\infty-1)^{1/q}$. Thus a sufficient bias for Hilbert–Schmidt membership is $p>(1-2^{-1/2})/(1-3^{-1/2})=0.69299279\ldots$, by the fractional-moment estimate in the biased class theorem. [Class-tail and fractional-moment estimates](BIASED-CLASSES.md)

## A native obstruction to the Boolean OR coupling

For independent fair parity words $w,v$, the word $w\mathbin{\mathrm{OR}}v$ has exactly the critical Bernoulli-$3/4$ law. Suppose the same parity mask $s$ gives finite reverse edits on both words. Among the changed positions write $n_{ij}$ for the number carrying $(w,v)=(i,j)$. Preservation of the two individual odd counts gives $n_{00}=n_{11}$ and $n_{01}=n_{10}$. Thus the odd counts of BOTH the OR and the AND are preserved. This conclusion holds even without the additional plane requirement that the two raw edits be identical.

**FINITE-EXACT counterexample.** Even with identical raw edits, and even with all four words in *one* affine class, passing to the OR can destroy the endpoint constraint. At width 9 take the raw pairs $(196,204)$ and $(197,205)$. Their four parity words are $(276,76)$ and $(273,73)$, respectively. All four have weight 3 and canonical endpoint 11. Hence the common raw XOR 8 gives parity XOR 344 for every shared high raw tail within either pair. The two OR words, 277 and 77, each have weight 4, with endpoints **11 and 65**. Width 9 is the first such OR failure among nondegenerate affine raw planes whose two pairs are permanent finite edits. At width 11, the raw pairs $(11,14),(1907,1910)$ have common raw XOR 5 and common parity XOR 1381. Their OR words 1115 and 318 have endpoints 227 and 524, while their AND words 1091 and 294 have endpoints 2 and 65. Thus taking both Boolean combinations together still loses arithmetic information. The counts retained by the critical coupling do not recover the missing ternary endpoints. [Finite replay](ternary_walsh.py)
