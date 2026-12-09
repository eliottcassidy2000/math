# The second Pythagorean orientation is exactly the first Moore split

**Main theorem, with marks specified.** On the Gaussian/Pythagorean family below, the appearance of a second primitive orientation is equivalent to obtaining a nonsplit two-sheet cover of the three Berggren collision charts. Completing the rooted local graph then changes it from \(C_5\) to the Petersen graph. A **second** marked exchange turns the Petersen deck involution into the exact Platonic involution \(1+2+2\) on five intrinsic stars. The full \(2^{r-1}\)-sheet family can never produce another diameter-two Moore graph by the same construction when \(r\ge3\); the two-sheet transition is uniquely special in this precise sense.

Inputs: the [29-step Fermat torus theorem](../fermat_square_torus_first_split_20261209/README.md), the [Berggren three collision types](../prime_cycle_surfaces_20261207/OCTAHEDRAL-FORKS.md), the [five marked Platonic tournament states](../cube_marked_ternary_platonic_local_20261209/README.md), the concurrent [square-sum prime ports and reversible 65 rehearsal](../squaresum_prime_ports_ferrers_65_20261209.md), the [Ferrers 8–9 fork](../squaresum_ferrers_routed_zeckendorf_fork_20261209.md), the [ternary square-sum splice](../ternary_ferrers_square_sum_splice_20261209/README.md) and the [65-symbol inverse bank](../inverse65_zeckendorf_20261103/README.md). The result here does not identify the older 65-symbol bank with the number-theoretic ring of size 65.

## 1. Make the two-sheet cover arithmetic

Let \(N=X^2+1\) with \(X\) even; take \(N>1\), and exclude the prime 3 from this Gaussian chart. Every prime divisor of \(N\) is split in \(\mathbb Z[i]\), because it sees a square root of \(-1\); all these primes are \(1\bmod4\). The canonical primitive point \(1+iX\) chooses one of the two Gaussian signs at each prime packet \(p^e\Vert N\). Switching entire packets independently gives \(2^r\) representations before global conjugation and \(2^{r-1}\) primitive orientations up to global conjugation and units, where \(r=\omega(N)\). CRT identifies the sheets with the roots \(\iota^2=-1\bmod N\) modulo overall sign, using the matching of Gaussian prime signs to the two roots at each prime power. A second orientation is equivalent to \(r\ge2\); it is not equivalent to “composite” on arbitrary inputs because prime powers also have one orientation. On Fermat rungs the prime-power exception is impossible by the earlier power-factor argument.

Take Euclid slopes \(t\) in the Berggren maps \(A=2-1/t\), \(B=2+1/t\), \(C=t+2\). Using the projective chart at poles, the pair collision sets are
\[
 AB:\{0,\infty\},\qquad BC:\{1,-1\},\qquad CA:\{\iota,-\iota\}
\]
at each prime power. Globally each set has independent local signs, considered modulo simultaneous reversal. Choose any \(\eta\bmod N\) with \(\eta^2=1\); local signs are independent because the roots of 1 are simple. Write
\[
 f(t)=\frac{t-1}{t+1},\qquad
 AB\xrightarrow{f} BC\xrightarrow{\iota\,\cdot}CA
 \xrightarrow{f^{-1}(\eta\,\cdot/\iota)} AB ,
\]
where the \(\iota\) in these maps is the **fixed canonical** \(X\bmod N\), and points in the CA chart can also carry any mixed root. These are invertible projective linear maps over the ring (2 and \(\iota\) are units). Reversing any route uses its inverse. The return is \(f^{-1}\eta f\); thus on the common sign labels it translates by \(\eta\). Overall \(\eta=\pm1\) gives trivial return after the quotient; any other \(\eta\) gives free two-sheet orbits. A nontrivial \(\eta\) exists iff there is a second orientation. This is not just a three-box tally: the two routes around the triangle to the same chart give different sheets. The single sheet cannot realize that distinction.

There is a common **marked source of the twist** at 65 and \(F_5\) through \(F_8\). At a prime packet choose \(\eta\) to be the local quadratic character \((3/p)\). Both 65 and the Fermat rungs \(F_n\), \(n\ge1\), are \(5\bmod12\). When they are a product of two distinct primes, the two characters are opposite, by quadratic reciprocity. When \(N-1\) is a power of two, both factors \(p,q\) of a semiprime \(N\) have the same \(\nu_2(p-1)=\nu_2(q-1)\): otherwise the smaller valuation survives in \(N-1\), contradicting \(p-1,q-1<N-1\). Thus the CRT sign element is \(3^{\mathrm{lcm}(p-1,q-1)/2}\bmod N\) by Euler's criterion (the exponents in each factor are odd multiples of its own half-order of the multiplicative group). This exponentiation display uses information about the factors; it is not an efficient way of finding them unassisted. Section 4 gives a separate signed square-sum extraction. With more than two prime factors the base-3 character alone need not suffice; any nonglobal square root of 1 still produces a two-sheet orbit.

## 2. The precise Moore degree jump, and why it stops there

A rooted diameter-two Moore graph of degree \(k\) has \(k\) branches at distance one, each with \(k-1\) last-layer pins. Two last-layer fibers have a direct matching and \(k-2\) two-step matchings via the other fibers; for a given pin these give **all different** images in the destination fiber. Otherwise there is a triangle or square. In the present construction the three transports are those matchings in degree 3.

* **One sheet:** only \(k=2\) fits the exact pin budget \(k-1\). Take any two of the chart labels (or use AB and BC as the base choice). Attach their singleton pins by the matching, then add one branch vertex per pin and the common root. This gives \(C_5\). Trying to retain all three branches with only one pin per branch would give a triangle on the pins.
* **Two sheets:** use all three charts. The triangle's nontrivial return implies the three matchings, up to changing sheet labels within fibers, are all cross-matchings: the last-layer graph is \(C_6\) rather than two \(C_3\)'s. Add the three branch vertices and the root. This is Petersen. Explicitly use five symbols \(u,v,w_1,w_2,w_3\). The root is \(\{u,v\}\), branch \(j\) is \(\{w_1,w_2,w_3\}\setminus\{w_j\}\), and its pins are \(\{u,w_j\},\{v,w_j\}\). All the displayed edges are precisely disjointness of two-subsets. This proves diameter two and girth five; it is a glued finite graph, not a claim about a dodecahedron embedding of the original arithmetic graph.

**Uniqueness of the jump within this pin rule.** If all \(2^{r-1}\) orientations are used as pins per branch, one would need \(k=2^{r-1}+1\). For a diameter-two Moore graph adjacency satisfies \(A^2+A=(k-1)I+J\). Off the constant line the two roots are \((-1\pm\sqrt{4k-3})/2\). If the discriminant is nonsquare the multiplicities are equal by rationality, and trace zero then forces \(k-k^2/2=0\), i.e. \(k=2\). In our family \(4k-3=2^{r+1}+1\); the only positive power of two plus one that is a square is 9 (factor consecutive even divisors \(d-1,d+1\) of \(d^2-1\)). Hence only \(r=1,2\) can use **all** the sheets in a Moore graph. Higher rungs give recursively embeddable two-sheet sectors, not higher Moore degrees of this form. This is a structural reason the first split is special, not a claim that the higher orientation cubes disappear.

### Why five appears on the Petersen side

The five maximum independent sets of Petersen are intrinsic. In the two-subset model each is the four edges of a star on one symbol: an intersecting family of pairs with no common point is contained in a triangle and has size at most three. The pure deck swap is \((u\,v)\) on these five stars and fixes the other three. **It is not yet Platonic duality.** Mark the CA branch (the square-root branch), say branch 1, and exchange its two underlying symbols \(w_2,w_3\). Now perform this exchange **together** with the deck swap. The resulting involution is \((u\,v)(w_2\,w_3)\) fixing \(w_1\). Identify the fixed star with tetrahedron; its two paired stars on the root with cube/octahedron; and the other pair with dodecahedron/icosahedron. Naming the two polarities within each pair is a convention, but the fixed point and paired orbits are exact. It recovers the previous \(1+2+2\) duality and explains why forgetting the branch mark gives the wrong involution.

## 3. 65 rehearses the split; Fermat adds a synchronized clock

At \(65=8^2+1=(5)(13)\),
\[
 1+8i=(1-2i)(-3+2i),\qquad
 (1+2i)(-3+2i)=-7-4i .
\]
The spinors \((1,8),(4,7)\) give \((16,63,65)\) and \((33,56,65)\). The 65-square torus has proper quotients of orders 5 and 13, with periods of Manhattan lengths 3 and 5, respectively. The four roots of \(-1\) are \(8,18,47,57\), in two sign pairs. Here \(\eta=3^6=14\bmod65\), and \(14\cdot8=47\bmod65\) switches the orientation. The exact same three-chart Petersen construction works at \(F_5\), where \(\eta=2928082230\) and sends \(65536\bmod F_5\) to \(4248129914\); it works also at \(F_6,F_7,F_8\), even though \(F_8\) did not split at the first dyadic angular layer in the earlier proof.

Why is 65 a rehearsal, not an extra Fermat rung? Its local orders of doubling are 4 and 12, at 5 and 13. In the **Fermat** setting \(N=2^{2^n}+1\), the local order is always \(2^{n+1}\), independent of prime packet, so the nonzero doubling graph has uniform cycle length, even at a composite rung. The 65 object reproduces the spatial split but not the full synchronized Fermat clock.

As a check on the requested initial run: the triangle \(F_0=3\) is the separate initial prime-odd-cycle seed (it has no square root of \(-1\)); each of \(F_1,F_2,F_3,F_4\) has one Gaussian orientation, and \(F_5\) is the first with a second. This picks out the observed **initial five** without claiming all later rungs split. A later Fermat prime would give the one-sheet state again. Prime odd cycles have no proper nontrivial marked directional quotient; composite odd cycles do. Each odd cycle is Moore at its own diameter, but only \(C_5\) is the diameter-two member. The earlier ternary [Collatz carry/walk](../ternary_walk_central_carry_20261209/README.md) supplies another nontrivial return erased by projection, and [Hadwiger–Nelson](https://arxiv.org/abs/1804.02385) and [TREE(3)](https://github.com/elliotglazer/hadwiger-nelson-tree3/) supply different geometric and bad-sequence obstructions. Neither a planar coloring claim, a Collatz descent claim, nor a TREE(3) bound is needed to make this transition exact.

The repetition is explicitly CRT. Adjoining a coprime split prime power doubles the Gaussian sign cube; after quotienting by overall sign, an old second orientation admits compatible lifts with the new coordinate fixed. Raising an existing prime's power does not create a new sign, by simple-root lifting. Thus every old two-sheet circuit has lifts in larger product charts, without treating the entire lifted object as one larger Moore graph. This is the precise embedding sense of the micro/macro analogy.

## 4. Square-sum geometry reads the sign sheets, with an exact finite window

The [concurrent prime-port result](../squaresum_prime_ports_ferrers_65_20261209.md) already reads factor pairs from common neighbors, and builds the \(1+2^6=65\) tournament with a reversible 64-to-27 seam quotient. There is a complementary **square-root port**, not just a factor-pair count.

For residues \(a,b\bmod N\), choose \(a_0\in\{1,\ldots,N\}\) representing \(a\). Take \(N\) consecutive square-root labels \(s=M,M+1,\ldots,M+N-1\) with \(M^2>2N\). For each label draw the ordered edge \(a_0\to s^2-a_0\) in the square-sum graph exactly when the second vertex has residue \(b\) (both endpoints are positive and distinct). Thus the root-labeled reflection is written as a directed port; its inverse is the same reflection \(x\mapsto s^2-x\). There are exactly
\[
 K_N(a,b)=\rho_N(a+b),\qquad
 \rho_N(c)=\#\{s\bmod N:s^2=c\bmod N\}
\]
edges in the port. No density limit or unconstrained algebraic edge is needed; all the edges exist below \((M+N-1)^2\). The result is independent of the starting root label \(M\) and of which endpoint is read. Negating one argument turns the same kernel into the square-difference version, so the two directions can be read without conflating sums and differences. The labels, not just unweighted existence of edges, are crucial.

In particular the \(-1\) column carries exactly \(2^r\) labels on the Fermat/65 family. Use their residues to recover the actual signs: if \(u\) is any root other than \(\pm X\), then \(\gcd(u-X,N)\) is a proper factor. The label ratio \(u/X\bmod N\) is a nonglobal \(\eta\) and can run the Moore chart. At 65 choose \(a_0=1,b=63\), and the band \(12,\ldots,76\); the four actual labels are \(18,47,57,73\). Taking \(u=18\) recovers \(\gcd(18-8,65)=5\). Multiplicities factor exactly over CRT for coprime moduli, so adjoining a new prime duplicates the unit-root channels while retaining the earlier addresses.

For unmarked windows the early fluctuations have an explicit leading limit as well. Count ordered pairs of labels in \([1,L]^2\) with their prescribed residues, with square sum and distinct endpoints. For a root label \(s\), the unrestricted number of ordered pairs of sum \(s^2\) is approximated, with error \(O(1)\), by \(w_L(s)=\min(s^2,2L-s^2)_+\) on \(s\ge0\). In the fixed input residue class divide by \(N\) and incur at most \(O(1)\) more error, including the possible diagonal. Summing over each of the \(\rho_N(a+b)\) root progressions differs from the corresponding integral divided by \(N\) by \(O(L)\) per progression, since \(w_L\) has total variation \(2L\). Therefore the count is
\[
 \rho_N(a+b)\left[\frac{4(\sqrt2-1)}{3N^2}L^{3/2}
    +O\!\left(\frac{L}{N}+\frac{\sqrt L}{N}+1\right)\right],
\]
with an absolute constant in the error for each root progression, since \(\int_0^\infty w_L(t)\,dt=4(\sqrt2-1)L^{3/2}/3\). Hence the same exact integer kernel is recovered asymptotically after normalization. This is one precise meaning of stable arithmetic appearing after irregular finite windows, not a claim that the whole unmarked graph becomes prime-periodic.

**All divisors are in the singular spectrum.** Set \(D_N(a,b)=\rho_N(a-b)\). Then \(K_N\) is \(D_N\) followed by negation of the input, hence has the same singular values. The Fourier eigenvalues of \(D_N\) are \(G_N(k)=\sum_{x\bmod N}e^{2\pi i kx^2/N}\). There is an elementary exact norm calculation: change variables \((x,y)\mapsto(x-y,x+y)\) in \(|G_N(k)|^2\), invertible since \(N\) is odd. The inner sum in the second variable vanishes except on the \(\gcd(k,N)\) values of the first variable satisfying \(ku=0\bmod N\). Therefore
\[
 \operatorname{Spec}(K_NK_N^{\mathsf T})=
 \{ Nd\text{ with multiplicity }\varphi(N/d):d\mid N\}.
\]
Thus the stable weighted square-sum graph recovers all divisors even if the residue labels are permuted. For 65 the squared singular values are \(65,325,845,4225\), with multiplicities \(48,12,4,1\). This spectral detector does not require the special \(X^2+1\) input or a palette convention, and is distinct from the earlier square-*torus* spectral detector. It is not a faster factoring algorithm: the port deck itself has a large explicit window.

## 5. Ferrers/Zeckendorf: the smallest quotient that preserves both directions

Let a canonical Zeckendorf address \(x=\sum_{j\ge2}\epsilon_j F_j\) use Fibonacci numbers \(F_2=1,F_3=2,\dots\), no consecutive ones. Put \(Y(x)=\sum\epsilon_j F_{j+1}\). The modular pair
\[
 (x,Y(x))\bmod N
\]
is exactly the reversible two-direction register. A formal index shift acts by \(A(x,y)=(y,x+y)\), inverse \((x,y)\mapsto(y-x,x)\); all Fibonacci carries preserve both coordinates. Formal backwards shift is on this register, not a promise that every shifted-down canonical word remains in the original allowed digit domain. Any quotient which reads the scalar mod \(N\) and permits forward shift must know the next scalar \(Y(x)\bmod N\); conversely this pair suffices to read both shifts. All \(N^2\) pairs really occur, as shown next, so this quotient is **minimal** by cardinality.

The exact consecutive read is
\[
 Y(x)=\lfloor(x+1)\varphi\rfloor-1 .
\]
Indeed \(F_{j+1}-\varphi F_j=(-\varphi^{-1})^j\), and summing the even-only or odd-only extremal tails gives the strict bounds \(-\varphi^{-2}<Y(x)-\varphi x<\varphi^{-1}\) for finite canonical words. This gives the displayed floor. On a fixed scalar fiber \(x=a+kN\), the second residue therefore follows the \(N\)-interval itinerary of a golden rotation, at initial phase \(((a+1)\varphi-1)/N\) (taking the floor commutes with subtracting 1). Density gives all \(N\) second residues on each fiber. Quantitatively choose a Fibonacci convergent denominator \(q>3N\), of order \(N\): its first \(q\) rotation points each lie within \(1/q\) of a permuted regular mesh, and their largest gap is at most \(3/q<1/N\). The full address deck thus appears within \(O(N^2)\) consecutive integers, optimal order by cardinality.

At 65 the scalar residue of 0 and of \(65=55+8+2\) agrees, but the next scalars are 0 and \(89+13+3=105\), hence residues 0 and 40. The exact integer replay shows the smallest full window is \(0,\ldots,5783\); the final new pair is \((63,62)\), with \(Y(5783)=9357\). The reversible clock has period 140: modulo 5 the companion matrix has repeated eigenvalue 3 and nonzero unipotent part, hence order 20; modulo 13 its discriminant 5 is nonsquare, its eigenvalue over \(\mathbb F_{13^2}\) has norm \(-1\), hence has order dividing 28 but not 14 or 4, so order 28. CRT gives \(\mathrm{lcm}(20,28)=140\). These are Fibonacci clocks, separate from the doubling clocks 4 and 12.

The earlier 65 tournament quotients \(64\to27\) by three pair-loads and preserves up/down multiplicity per coordinate. Here the two-coordinate Fibonacci quotient preserves **literal forward and backward shifts**, and the square-root quotient preserves literal reflection labels and their arithmetic sheet. They exemplify the same repair principle but are not the same quotient: retain the next coordinate or sign when the coarse scalar cannot decide it.

**Next arithmetic target.** On an unresolved Fermat rung, find a nonglobal square root of 1, or equivalently a second sign orbit in the \(-1\) square-sum port. The graph constructions spell out exactly what that would buy and do not supply the root on every later index. The five initial primes are therefore a proved initial segment, not a proof that only five exist.

Replay: node replay.cjs. It checks the 65 and F5–F8 twists, the Petersen and five-star rules, finite square-sum root labels, and the minimal 65 register window with exact integers.
