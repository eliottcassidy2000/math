# Arithmetic transport: directed comparisons, carry triangles, and prime phases

The common property is **transport of a difference**. A tournament directs an additive comparison; its marked edge still has a difference, and a scalar must transport that difference from one edge to another. Addition is read by triangle closure, multiplication by composition of scalings, and distributivity by a commuting square. One unmarked tournament cannot contain all these symmetries. This note gives the minimal family of orientations, exact local arithmetic between its buckets, and precisely what must be retained when an operand is shared. The companion [radix state theorem](RADIX.md) measures the obstruction at the digit level.

Inputs: [even/odd center-bucket arrangement](../metagraph_even_odd_center_buckets_20261209/README.md), [decimal missing-address graph and conditional decoder](../central_words_and_decimal_holes_20261209/DIGITS.md), [Collatz \(9/4\) circulants](../collatz_modular_multiplication_tournament_classes_20261127/README.md), [Euler–Moore covers](../ternary_euler_moore_curry_20261209/README.md), [Ferrers golden carry and norm fibers](../zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), [prime hexagon and duality square](../prime_hexagon_duality_square_twin_wheel_20261208.md), [aliquot selective phase recovery](../aliquot20_phase_tomography_20261209/SELECTIVE-REPAIR.md), and the repo's [Witt/necklace transfer](../../../04-computation/witt_necklace_s90at.py).

## 1. Which part of multiplication fits inside one tournament?

Let \(R=\mathbb Z/N\) with \(N>1\) odd and \(U=R^\times\). Direct \(x\to y\) iff \(y-x\in D\), where \(D\) chooses exactly one from each nonzero pair \(d,-d\). Translations preserve the tournament. A unit \(u\) takes it to \(uD\). The comparison diagram has
\[
d(x,z)=d(x,y)+d(y,z),\qquad d(ux,uy)=u\,d(x,y).
\]
Thus on edges the mixed axiom is the physical diamond \(u(x+d)=ux+ud\). If the difference colors and a unit edge 1 are retained, the translation group gives the additive cyclic group, and each scaling is the unique additive endomorphism carrying 1 to its named value. Composition recovers multiplication; pointwise addition recovers the addition of the scales. This reconstruction uses the monogenic additive group and the generator, not the bare orientation. Directions alone do not determine the colors.

Let \(H\subset U\) be its unique odd-order part. Any stabilizer of \(D\) in \(U\) has odd order: an involution in it would be a nonidentity vertex permutation of order two, swapping the endpoints of an arc. Conversely every orbit of \(H\) on nonzero differences is disjoint from its negative, because sending \(d\) to \(-d\) with an odd-order map is impossible in odd order. So an \(H\)-invariant orientation exists by choosing one orbit from each opposite pair. Its stabilizer is exactly \(H\). This proves:
\[
 \boxed{\text{minimum size of a unit-stable family of Cayley tournaments}
         =|U/H|=\prod_{p^e\parallel N}2^{v_2(p-1)}.}
\]
“Family” permits a unit to move between different orientations on the same fixed vertex set. Any nonempty unit-stable family contains a full orbit. This extends the one-multiplier construction to every unit simultaneously, and separates the invisible odd part from the minimum even phase family.

There is also an exact Euler product for the number \(A(N)\) of orientations on the fixed labels attaining that minimum orbit size:
\[
 \boxed{1+2\log_2 A(N)=\prod_{p^e\parallel N}\bigl(1+e\,2^{v_2(p-1)}\bigr).}
\]
Indeed the additive-order-\(q\) layer (\(q\mid N,\ q>1\)) is a copy of \((\mathbb Z/q)^\times\), and \(H\) maps onto the odd unit part there by reduction and CRT. It leaves \(2^{v_2(\varphi(q))}\) orbits, paired by negation. Each pair contributes one free bit. Sum over divisors including the missing singleton \(q=1\), then factor by primes. At \(N=9\), four tournaments attain minimum phase-family size two. At \(N=15\), 128 tournaments attain size eight (sixteen minimal unit families); at \(N=45\) the numbers are 4096 tournaments and size eight; at \(N=161\) there are sixteen tournaments and minimum size four. The product is an exact local-to-global law for this orientation entropy, not an analogy between a path count and zeta.

**Primitive phases by Möbius inversion.** On odd integers denote the minimum orbit size by \(g(N)=|(\mathbb Z/N)^\times|_2\), with \(g(1)=1\), and the entropy count by \(E(N)=1+2\log_2 A(N)\). The actual difference layers give \(E=1*g\), Dirichlet convolution, so \(g=\mu*E\): subtract the smaller additive-order layers to recover the primitive phase count. In particular it has the literal Euler series
\[
 \sum_{N\ {\rm odd}} E(N)N^{-s}
 =\prod_{p\ {\rm odd}}\frac{1+(2^{v_2(p-1)}-1)p^{-s}}{(1-p^{-s})^2},
 \qquad \Re s>1.
\]
The convergence range here follows without a prime-count estimate. For \(\sigma>1\), expand \(2^{v_2(p-1)}=1+\sum_{1\le j\le v_2(p-1)}2^{j-1}\) and bound the sum for primes \(p\equiv1\bmod2^j\) by the sum on all \(1+2^j m,\ m\ge1\). This makes the total \(\sum_p 2^{v_2(p-1)}p^{-\sigma}\) convergent by \(\sum_j2^{j(1-\sigma)}<\infty\). This is additive tournament geometry producing a primitive/divisor convolution and an actual multiplicative Euler product.

**One sign fails for a mixed modulus.** Suppose every unit is required either to preserve or to reverse a *single* tournament globally. Its effect would be a character \(\eta:U\to\{\pm1\}\), with \(\eta(-1)=-1\). On a nonzero difference supported on just the \(p\) coordinate, every unit trivial on that coordinate fixes its direction. Therefore \(\eta\) must factor through that local \(p\)-unit group, for every prime \(p\mid N\). If there are two primes this forces the trivial character. For a single \(p^e\), the requirement is possible exactly for \(p\equiv3\bmod4\), since \(U_{p^e}\) is cyclic and \(-1\) must be sent to \(-1\). A local quadratic-character orientation on the first nonzero digit supplies the converse. At even \(N\) there is no translation-invariant tournament at all: translation by \(N/2\) swaps a pair. For the additive graph alone one can keep the unique order-two difference unoriented, keeping the other differences signed. A two-sheet or partially oriented object is needed there, not a purported extra directed edge.

## 2. Prime-local geometry: valuation and first nonzero digit

At \(N=p^e\), write a nonzero difference \(x=p^a u\), \(u\) a unit modulo \(p^{e-a}\). Its local bucket is \((a,i)\), where \(i=\log_g(u\bmod p)\bmod t\), \(t=2^{v_2(p-1)}\) and \(g\) is a primitive root mod \(p\). Set \(h=(p-1)/t\). This is independent of the choice of representative \(x\); the choice of \(g\) only names phase coordinates. Precisely the \(H\)-orbits are these buckets. Each has \(h p^{e-a-1}\) members, and negation adds \(t/2\). A choice of half of these phases at each \(a\) gives the directions above. Valuation balls give the rooted \(p\)-ary tree of common low digits. The phase is the directed comparison at the first differing digit.

- **Multiplication:** the output bucket is \((a+b,i+j)\) if \(a+b<e\), otherwise zero. In particular the arithmetic is deterministic on the bucket grid for isolated multiplication.
- **Addition at unequal valuations:** the shallower bucket survives exactly, since the other input vanishes at its first digit.
- **Addition at equal valuation \(a\):** let \(C_i\subset\mathbb F_p^\times\) be the phase coset. For \(k\) at the same valuation the exact number of ordered pairs is
\[
 p^{2(e-a-1)}\#\{(u,v)\in C_i\times C_j:u+v\in C_k\}.
\]
These finite affine triangles are the actual additive inputs to the multiplicatively defined colors. Equivalently expand the three coset indicators in characters of the cyclic \(t\)-phase group to get the usual finite-field character sums. For the deeper case \(j=i+t/2\), there are \(h\) cancelling leading digit pairs, and each individual output divisible by \(p^{a+1}\) (including zero) occurs exactly \(h p^{e-a-1}\) times: choose the first lift, then the second is forced. If phases are not antipodal there is no deeper output. So cancellation opens a deeper digit tree, uniformly at this marginal level, but does not choose a unique new direction.

These laws compose on independent uniform samples from buckets: the odd unit action makes each output uniform on its bucket (apply the same unit to both additive inputs; for product apply it to just one). CRT makes independent local channels a genuine product geometry. In particular the prime exponent shift is the valuation direction of this same chart, not a globally additive coordinate. On nonzero positive integers the full array \((v_p(n))_p\) identifies multiplication with primewise exponent addition. The Euler multiplication operator acts by one shift in its own prime coordinate. Thus the graph with arrows \(n\to pn\) and labels \(p\) is a product of directed rays, truncated by a number-theoretic size bound if desired. Divisor convolution is composition of these shifts; inversion of \(\prod_p(1-S_p)^{-1}\) gives the squarefree signed Möbius mask by choosing at most one step on each prime ray. This is formal coefficientwise (only finitely many divisors for a given integer); analytic Euler products still require their convergence hypotheses. It refines the previous odd Moore return cover: the cover is one realization of a prime-coordinate digit, not a replacement for this marked product.

## 3. Shared operands need relative labels, not more precise marginals

Modulo 7 let the two phase cosets be \(H=\{1,2,4\}\) and \(-H\). If a value \(x\) is in \(H\), then \(x+x=2x\) is in \(H\). Treat two copies of its phase label as independent inputs and you allow \(1+2=3\in-H\). Thus even exact structure constants for single buckets do **not** define a deterministic ring of collapsed states. The error is losing that the two appearances refer to the same value.

There is an exact minimal repair for cancellation queries. For a nonzero tuple in \(\mathbb Z/p^e\), choose an anchor among the components of lowest valuation. Retain its phase and every other component's valuation; strip the corresponding powers of \(p\), and retain the ratio of the resulting unit to the anchor unit, reduced at that component's precision. These data classify the **joint orbit** under one shared \(h\in H\): if marks agree, the ratio of the two anchor units lies in the odd subgroup at its precision and lifts to \(H\). Applying it matches all the other components by the recorded ratios. Conversely these readings are invariant under common scaling.

For a component at valuation \(a_i\) and anchor \(x_0\) at valuation \(a_0\), the family of exact cancellation queries \(x_i-rp^{a_i-a_0}x_0=0\), over the named units \(r\) at the required precision, singles out its ratio. Hence any observation scheme completing these queries must retain that relative mark or equivalent information. It need not retain it for comparisons that never reuse the scale. On an \(m\)-tuple of units the sharp joint-orbit count is \(t|U|^{m-1}\), rather than the \(t^m\) independent labels.

Keep the degree as well when comparing an input and its product: under a common change of unit \(h\), a degree-\(r\) homogeneous expression scales by \(h^r\). For unit channels of weights \(r_i\), and a weight-one unit anchor \(s\), dividing each \(x_i\) by \(s^{r_i}\) gives the corresponding invariant normalized ratio; addition takes equal weights and multiplication adds weights. A named anchor carries the unit for inhomogeneous comparisons. Forgetting that degree is another way to make distributivity look like a false identity of marginal tables.

## 4. An additive spectral probe reads exactly one multiplicative depth

For a minimum-family tournament at \(p^e\), let \(s_a(u)=\pm1\) be its signed direction on first digits \(u\in\mathbb F_p^\times\) at valuation \(a\). The skew adjacency matrix is the translation kernel with these signs. Its eigenvalue at additive character \(x\mapsto e^{2\pi i\xi x/p^e}\), using the outgoing-minus-incoming sign convention, is the additive Fourier read of the difference sign. At \(\xi=p^j\) the exact read is
\[
 \boxed{\lambda_{p^j}=p^j\sum_{u=1}^{p-1}s_{e-j-1}(u)e^{2\pi i u/p}},
 \qquad 0\le j<e .
\]
Indeed at each valuation \(a\) sum the higher unit digits after fixing the leading one. When \(e-a-j>1\), their additive characters cancel. When \(e-a-j\le0\), the character is constant and the opposite directions cancel. Only \(e-a-j=1\) survives, and it has \(p^j\) equal lifts. In particular a primitive additive probe sees the **deepest** multiplicative layer, not the shallow edges. Multiplying the frequency by a unit Galois-transports that layer and exposes no other depth.

The exact algebraic read at each listed frequency determines that layer, not just a moment. If two sign lists give the same read, their difference is a degree-\(\le p-1\) rational polynomial with zero constant term vanishing at a primitive \(p\)-th root. The minimal polynomial \(1+X+\cdots+X^{p-1}\) forces it to vanish identically. These \(e\) marked frequencies recover the whole tower, and fewer such single-frequency probes cannot do so: each frequency sees only one layer, whose antipodal choices are otherwise independent. This is an exact additive Fourier / multiplicative valuation junction, like the earlier [metagraph Walsh sheets](../metagraph_walsh_sheet_forms_20261208/README.md), now on an arithmetic comparison graph. Over composite odd \(N\), one sample per nontrivial additive conductor is sufficient for rational signed orientations by Galois conjugacy and Fourier inversion; do not treat coupled CRT signs as an independent product without a mark.

## 5. What the representation does and does not give

The directed geometry is not a replacement axiom system for all of number theory. It exhibits one shared mechanism: **edge differences add, scale maps compose, and locally indivisible carries or relative unit phases are the minimum extra data for transport**. The mixed law lives on a *marked diagram*, not the isolated value at a vertex. In the decimal graph the 1→2→4 exception was a lost boundary route; in Ferrers addition a carry can have no visible net effect in one projection; in the preceding even/odd tournament there were equal count buckets with different neighbors. Here the missing data are explicitly classifiable: deck phases for one edge, ratios on shared edges, and (next note) the exact residual polynomial at a radix cut.

[Replay](replay.cjs) checks the smallest phase families, the prime-power structure constants, and the minimum radix-window counts. These are finite checks of the construction; the general theorems are the proofs above and in [RADIX.md](RADIX.md).
