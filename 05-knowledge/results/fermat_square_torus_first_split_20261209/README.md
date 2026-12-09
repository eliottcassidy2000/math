# The first Fermat torus split: a shortest-loop theorem and a dyadic branch law

**Proved.** A Fermat number is composite exactly when its marked square torus has a proper quarter-turn-compatible quotient. Among **all** Fermat indices the shortest noncontractible loop on any such quotient has length 29, attained only at the 641-vertex quotient of \(F_5\), up to the grid symmetries. The dyadic valuation of the first competing Pythagorean branch is controlled by an exact parity law on a factor cube. The \(F_5\) short-leg mechanism cannot simply repeat indefinitely; one proposed recurrence already fails at \(F_8\).

This strengthens the [Gaussian wedge](../fermat_bott_petersen_spinor_gate_20261209/README.md), [moving Farey seam](../fermat_moving_farey_seam_20261209/README.md), [six Berggren collisions](../prime_cycle_surfaces_20261207/OCTAHEDRAL-FORKS.md), and [Bott marked-unit test](../fermat_bott_doubling_gaussian_petersen_spin_20261209.md). In particular the earlier Farey result already found the Euler row and the Gaussian alternative; what is new here is the optimized graph invariant across **all indices**, its valuation layer, and a rigid finite-leg/rung restriction. External baselines are [Euler's paper](https://arxiv.org/abs/math/0501118), [Conrad's derivation of the factor restrictions](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf), and [Brent's established factorizations](https://maths-people.anu.edu.au/~brent/pd/rpb161.pdf). The existence of a sixth Fermat **prime**, as opposed to the sixth Fermat number, remains open.

## 1. What actually breaks at the sixth number

For \(n\ge1\) set \(F_n=X^2+1\), \(X=2^M\), \(M=2^{n-1}\), and \(\beta=1+iX\). Start with the grid graph on \(\mathbb Z[i]\) with labeled steps \(E:z\mapsto z+1\), \(N:z\mapsto z+i\), their inverses, a marked origin and quarter-turn \(z\mapsto iz\). Define the Fermat graph as the quotient by the period lattice \((\beta)\). There are \(F_n\) sites, and one can label them by integers mod \(F_n\), with steps \(+1,+X\), because \(i=X\bmod(\beta)\). We mean quotients preserving the labeled steps and quarter turn, not arbitrary graph homomorphisms.

A connected pointed quotient in those labels is a translation quotient: if two vertices identify, all their translates by the generators and their inverses identify. The preimage of the root is therefore a subgroup of the grid. Quarter-turn compatibility makes it stable under multiplication by \(i\), hence a Gaussian ideal. Since \(\mathbb Z[i]\) is Euclidean, \((\beta)\subseteq(g)\subseteq \mathbb Z[i]\) with \(g\mid\beta\). It is proper and nontrivial precisely if \(1<\operatorname{N}g<F_n\). Conversely every such divisor gives the labeled cover. If \(F_n\) is composite, its odd prime factors are \(1\bmod4\) (the order of 2 mod such a prime is \(2^{n+1}\)); each rational prime therefore splits and one Gaussian direction divides \(\beta\). Indeed \(\beta\) and its conjugate are coprime, since any common divisor divides 2, so the factors distribute to exactly one direction. This proves the equivalence.

The shortest closed grid walk of **nonzero winding** on the quotient by \(g=a+ib\) has length
\[
\operatorname{sys}(g)=|a|+|b|.
\]
Indeed a walk upstairs ends at a nonzero multiple \(zg\), and a monotone grid walk to that displacement has the Manhattan length. For a nonunit \(z\) the Euclidean length is at least \(\sqrt2|g|\ge |a|+|b|\), so a unit multiple of \(g\) realizes the minimum. A proper divisor of \(\beta\) has neither coordinate zero: a rational integer of absolute value \(>1\) cannot divide its real coordinate 1. Thus a systole at most 29 forces \(\operatorname{N}g\le 28^2+1=785\).

**Global optimization.** For \(n\ge2\) every rational prime divisor \(p\) is \(1\bmod2^{n+2}\): the order is \(2^{n+1}\) and quadratic reciprocity supplies \((2/p)=+1\) since \(8\mid p-1\), so this order divides \((p-1)/2\). Every nonunit divisor is therefore at least \(2^{n+2}+1\), excluding \(n\ge8\) from the 785 region. For \(n=6\) the possible primes up to 785 are 257 and 769 (513 is composite); 257 already divides \(F_3\), and \(F_6\bmod769=362\). For \(n=7\) the only integer candidate is 513, composite. At \(n=5\) the possible primes are 257, 641, 769; 257 is used at \(F_3\), \(F_5\bmod769=20\), and
\[
 1+65536i=(25+4i)(409+2556i).
\]
No composite \(d\le785\) can consist of two prime factors counted with multiplicity each \(\ge129\). The earlier numbers \(F_1,\dots,F_4\) are prime (for \(F_4\), the only prime with the required shape up to \(\sqrt{65537}\) is 193, giving remainder 110). \(F_0=3\) is also prime and is outside this \(X\)-chart. In the 641-site torus the relation is literally 25 east steps plus 4 north steps; \(25+4\cdot154=641\), with \(X=154\bmod641\). The full \(F_5\) torus has systole 65537. Thus **29 is globally sharp, and the single minimizer is at \(n=5\)**.

There is no bounded-window propagation from this discovery. Every proper quotient at index \(n\ge2\) has systole at least \(\sqrt{2^{n+2}+1}\). A ball of graph radius \(R\) with \(2R+1<\operatorname{sys}\) has the same rooted labeled adjacencies as the corresponding ball of the infinite grid, including the quarter-turn. To detect a new quotient by seeing its first winding relation, the radius has to grow with \(n\).

## 2. The short loop really opens a Pythagorean branch

Conjugate just the short period \(25+4i\), holding the cofactor fixed:
\[
 (25-4i)(409+2556i)=20449+62264i.
\]
Hence the spinor \((20449,62264)\) gives a second primitive triangle at the **same** hypotenuse \(F_5\), with legs \(3458644095\) and \(2546473072\), instead of the canonical spinor \((1,65536)\). The product is primitive because the canonical one has one choice of Gaussian prime orientation at every rational prime and the change only reverses that choice; it never mixes orientations at a single prime. The short triangle of parameters \((25,4)\) itself has primitive legs 609 and 200 and hypotenuse 641. Its Farey partner comes from the cofactor after ordering coordinates; the exact cross relation is \(25\cdot409-4\cdot2556=1\).

A **fixed leg and fixed Lucas multiplier** is actually a restricted branch, not an arbitrary supply of future witnesses. If a prime factor has representation \(p=a^2+b^2=1+k2^{n+2}\), fixing \(b\ge2\) and \(k>0\) gives
\[
 a^2+b^2-1=k2^{n+2}.
\]
For each residue \(r\) of \(n+2\bmod3\), put \(Y=2^{(n+2-r)/3}\). The corresponding elliptic curve \(a^2=k2^r Y^3-(b^2-1)\) is nonsingular; scaling coordinates clears the leading coefficient in a Weierstrass model, and Siegel's finiteness of integral points applies. Thus every finite bank of fixed pairs \((b,k)\) can contribute at only finitely many indices. This does not limit an unbounded bank or varying just one coordinate.

The exact \(F_5\) lane \(b=4,k=5\) is even stronger: \(a^2+15=5\cdot2^{n+2}\) gives \(a=5u\) and \(5u^2+3=2^{n+2}\). [Le's solution, also recorded by Ellia–Menegatti, Corollary 7](https://dm.unife.it/philippe.ellia/Docs/Ellia-Menegatti_perfectNbs-arXiv.pdf#page=3), has just the positive solutions \((u,n+2)=(1,3),(5,7)\). They give norm 41 at the formal stage \(n=1\) (which does not divide \(F_1\)), and norm 641 at \(n=5\). This is a literal example of only the first few elements of a fixed leg construction surviving a dyadic condition. Its one admissible Fermat witness was used up at \(F_5\).

## 3. An exact dyadic cut on the cube of alternatives

Factor \(F_n=\prod p_j^{e_j}\), \(r=\omega(F_n)\), and pick the Gaussian factors of \(\beta\), \(\pi_j=a_j+ib_j\), normalized by odd real part and even imaginary part. One can choose signs with \(\prod\pi_j^{e_j}=\beta\). Here \(4\mid b_j\) since \(p_j\equiv1\bmod8\) for \(n\ge2\). The \(2^r\) sign selections (choose either packet or its conjugate) form a literal hypercube, with each edge changing one Gaussian choice. Identifying global conjugation gives the \(2^{r-1}\) primitive triangles, with no collisions by unique factorization. A Fermat number is not a proper prime power: an odd exponent \(s>1\) would give an odd nontrivial divisor \((q^s-1)/(q-1)\) of \(F_n-1\), while an even exponent would force two powers of two differing by two, forcing \(F_n=9\). Thus \(r=1\) iff prime. A triangle edge in this graph is a factor switch, not an arbitrary Berggren edge.

Write \(s_j=\nu_2(\operatorname{Im}(\pi_j^{e_j}))\) and \(\mu=\min_j s_j\). Then
\[
 s_j=\nu_2(b_j)+\nu_2(e_j).
\]
Indeed the tangent of a product combines by \(u\oplus v=(u+v)/(1-uv)\) for even tangents, and doubling replaces \(u\) by \(2u/(1-u^2)\), increasing its valuation by one. Taking an odd power leaves the first nonzero bit unchanged. None of the packet imaginary coordinates is zero, by Gaussian factor orientation.

For composite \(F_n\), some packet norm is at most \(F_n^{1/r}\); its nonzero even coordinate satisfies \(|b_{\rm packet}|<2^{M/r}\), because \(1+2^{2M/r}>(1+2^{2M})^{1/r}\). Thus \(\mu<M/r\), in particular \(\mu+2\le M\) here. Modulo \(2^{\mu+2}\), all products of tangents add linearly: the denominator correction has valuation at least \(3\mu\), and \(\mu\ge2\). The canonical tangent is divisible by \(2^M\). Consequently a sign switch across a subset \(S\) has resulting tangent
\[
 -\,2\sum_{j\in S} t_j \pmod{2^{\mu+2}},\qquad
 t_j=\tan(\pi_j^{e_j})=\frac{\operatorname{Im}(\pi_j^{e_j})}{\operatorname{Re}(\pi_j^{e_j})}.
\]
Here \(\tan\) denotes the Cartesian slope, not the tangent of a complex number. The least-valuation packet count is even: the original sum is 0 mod \(2^{\mu+1}\). So the parity cut on the switched least-valuation packets descends through the all-sign negate involution. Exactly **half** the primitive triangles, namely \(2^{r-2}\), lie on that cut and have even spinor coordinate of valuation \(\mu+1\); the other half have valuation at least \(\mu+2\). Equivalently the minimum valuation of the actual even Pythagorean leg is \(\mu+2\). This sharp split does not need a real-angle approximation or a probability model.

## 4. Relate the depth to the arithmetic of 2, and test propagation

Call a prime factor *sharp* if \(\nu_2(p-1)=n+2\). Since \(\operatorname{ord}_p(2)=2^{n+1}\), 2 is a quartic residue iff \(\nu_2(p-1)\ge n+3\). By the [Gauss quartic supplement as in Berndt–Evans, Theorem 3.17](https://mathweb.ucsd.edu/~revans/GaussJacobi1979.pdf#page=18), for \(p\equiv1\bmod8\) this is equivalent to \(p=a^2+64b^2\). By uniqueness of the prime's sum of squares, its Gaussian even coordinate is therefore divisible by 8 exactly in the nonsharp case; the sharp case is exactly \(b_j\equiv4\bmod8\). It follows that the minimum cut has \(\mu=2\) iff at least one sharp prime occurs with odd exponent. Such primes occur in even number: \(F_n\equiv1\bmod2^{n+3}\) for \(n\ge3\), and multiplication of the prime factors adds the bit of \((p-1)/2^{n+2}\) modulo 2, counting exponents. This shows why the visible \(F_5\) loop cannot be an unpaired sharp factor. It also distinguishes the triply repeated initial failure from the true structural invariant.

| Rung | \(\nu_2(p-1)\) for the two prime factors | \(\nu_2\) of the competing even spinor coordinate | \(\nu_2\) of its even leg |
|---|---|---:|---:|
| \(F_5\) | 7,7 | 3 | 4 |
| \(F_6\) | 8,8 | 3 | 4 |
| \(F_7\) | 9,9 | 3 | 4 |
| \(F_8\) | 11,11 | 4 | 5 |

The prime factorizations are those in [Brent](https://maths-people.anu.edu.au/~brent/pd/rpb161.pdf). The replay uses Gaussian division and integer square roots to produce the alternate spinors and check all entries without floating point. **\(F_8\) is an actual counterexample to “every composite Fermat rung splits in the first possible dyadic layer.”** The torus still splits there, but the first available valuation has moved.

A separate scale control: for any \(L\ge2\), set \(g=1+i2^L\). Its norm is odd, so the congruence \(i=X\bmod(g)\) imposes a single congruence on \(X\) mod its norm. By CRT choose \(X\) with that residue and \(\nu_2(X)=M\) for any \(M\ge L+2\), as large as needed to make \(g\) proper. These generic \(1+iX\) tori have a competing spinor whose even coordinate has valuation exactly \(L+1\), since conjugating \(g\) subtracts \(2\cdot2^L\) in the tangent to first bit. Thus arbitrarily delayed angular splits exist with the same kind of dyadic canonical slope. This is not a construction at \(X=2^M\): the norm of this chosen \(g\) is \(1+2^{2L}\), and \(\gcd(2^{2L}+1,2^{2M}+1)>1\) requires \(2L\) and \(2M\) to have the same 2-adic valuation. When \(M\) is a power of 2 this implies \(M\mid L\), impossible for \(M>L\). The exact exponent orbit, not just the valuation of the starting point, is the condition the next approach must keep.

**Open step:** force a proper Gaussian period on every \(1+i2^{2^{n-1}}\), without assuming a factor or bounding the angular depth of the first split. The shortest-loop theorem and the finite-leg result identify what changed at \(F_5\); the \(F_8\) comparison and the local ball theorem exclude propagating it by a fixed-radius or first-layer argument. None independently supplies the needed period on an unresolved rung.

Replay: node replay.cjs.
