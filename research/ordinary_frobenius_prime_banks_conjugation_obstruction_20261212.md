# When ordinary abelian varieties reach the rational Frobenius threshold

**Proved, local.** Let \(p_1,\ldots,p_k\) be distinct odd primes, \(k\ge2\), \(L=\prod_i p_i\), and \(N=\varphi(L)\). Read a Frobenius spectrum by raising each eigenvalue to each \(p_i\), forgetting its label. Let \(R_{\rm ord}\) be the least rank of an ambiguity between ordinary abelian varieties over a common finite field (the field may be chosen). Then:

* \(R_{\rm ord}=N\), with two simple varieties, **unless** \(k\) is even, every \(p_i\equiv3\pmod4\), and \(\gcd_i(p_i-1)=2\).
* In that exceptional case \(N<R_{\rm ord}\le2N\). No simplicity assumption is used in the obstruction. The upper bound is for possibly nonsimple varieties.
* Each construction below has agreement at exactly the multiples of the \(p_i\). In contrast, if one of two ordinary varieties is absolutely simple and they become isogenous over any finite extension, their agreement degrees are exactly the multiples of a single integer.

For example, \(\{3,7\}\) has no ordinary ambiguity at rank 12, although rank 12 is sharp over rational polynomials. The banks \(\{3,5\},\{5,13\},\{7,19\}\) attain ranks \(8,48,108\), respectively, in the ordinary sector. This extends the prior [rational threshold](https://github.com/eliottcassidy2000/each-problem/blob/0506d698d10a7ded0ff7ad3d20db3f8fe0ff68fe/deligne-companions/rational-prime-degree-exact-threshold.md) and [ordinary construction for 3,5,7](https://github.com/eliottcassidy2000/each-problem/blob/c6f4bfd197e1434fed63346b35990b91e1ae8a2b/deligne-companions/ordinary-sharp-rank-forty-eight.md).

## 1. Equality forces a common-axis element in a cyclotomic quotient

Put \(G=\prod_i G_i\), \(G_i=(\mathbb Z/p_i)^\times\), identified with the Galois group of \(F=\mathbb Q(\mu_L)\). Write \(c=(-1,\dots,-1)\). Subtract the two spectra and partition the signed difference into packets modulo \(\mu_L\). The power conditions are zero sums on each CRT coordinate line inside each packet. Follow one Galois orbit of packets. For one packet let \(E\) be the fixed field of its stabilizer, \(b=[E:\mathbb Q]\), and \(H\le G\) the image of that stabilizer in \(G\).

Recall the rational threshold proof: the stabilizer acts affinely on a packet, the kernel of the multiplier projection consists of full translations in some subset \(T\) of the prime coordinates, and on nontranslation coordinates with nontrivial multipliers the action has a common fixed center. Moving along zero-sum lines gives an entry outside all those centers. Its same-sign orbit has size at least \(|H_{\rm out}|\prod_{i\in T}p_i\), whereas \(|H|\le |H_{\rm out}|\prod_{i\in T}(p_i-1)\). The positive mass of all packets in the orbit is therefore at least \(b|H|\ge |G|\).

At rank \(N\) all inequalities must be equalities: \(T=\varnothing\), \(E\subseteq F\) since \(b|H|=|G|\), and the orbit of the chosen entry exhausts its sign. For each active coordinate, the same-sign slice at its center is empty. Summing the line equations along any *other* coordinate makes the total on that slice zero, so the opposite-sign slice there is empty as well. Every opposite-sign entry is therefore noncentral on all active coordinates; its orbit is free and exhausts its sign. If an axis acted trivially, the same slice argument would force the opposite sign to have the same constant coordinate, contradicting cancellation along that axis. Thus, upon recentering, the two signs are exactly two multiplicative cosets \(xH,yH\) in \(G\), each with coefficient of absolute value one.

The element \(s=x^{-1}yH\) in \(G/H\) is nonidentity and belongs to the image of **every** axis subgroup \(G_i\): use one opposite-sign entry on each line through \(x\). Also \(c\notin H\) if the roots are ordinary Weil numbers. Otherwise \(E\subseteq F\) makes actual complex conjugation stabilize the packet. A root \(\alpha\) would have \(\bar\alpha/\alpha\in\mu_L\); since \(\alpha\bar\alpha=Q\) for the common finite-field cardinality \(Q\), all slopes of \(\alpha\) would be \(1/2\), not 0 or 1.

In the exceptional case the order of \(s\) divides \(\gcd_i(p_i-1)=2\), so it is 2. Each \(G_i\) has cyclic order with exactly one factor of 2. Its involution maps to the unique involution \(s\) of its image. Hence the total conjugation \(c\) maps to \(s^k=1\), a contradiction. This uses the entire signed packet rather than just the complex parity cube.

## 2. Cyclic CM quotients and the ordinary construction

In all other cases there is a surjection \(f:G\to C_M\) with \(f(c)=M/2\) and a common nonzero \(s\in\bigcap_i f(G_i)\). Use additive coordinates on the cyclic factors \(G_i=C_{p_i-1}\).

* If the number \(u\) of primes \(3\bmod4\) is odd, map every generator to 1 in \(C_2\), and take \(s=1\).
* If \(u\) is even and some \(p_j\equiv1\bmod4\), take \(M=2^{v_2(p_j-1)}\); map the \(j\)-generator to 1 and all others to \(M/2\). Take \(s=M/2\). The \(j\)-involution contributes \(M/2\) and the other involutions contribute zero in total by the parity of \(u\).
* Otherwise all primes are \(3\bmod4\) and their number is even. Outside the exceptional case an odd prime \(\ell\) divides all \(p_i-1\). Set \(M=2\ell\); map the first generator to \(\ell+2\), the others to 2. Take \(s=2\). The first involution maps to \(\ell\), the others to 0.

Put \(H=\ker f\) and \(E=F^H\), a cyclic CM field of degree \(M\). Choose any prime \(\lambda\equiv1\bmod L\), which splits completely in \(F\) and \(E\), and label the primes of \(E\) above it by \(C_M\). Let \(I\) be the product of the primes in the consecutive first half \(U\) of this cycle. Complex conjugation sends \(U\) to its complement. Its translation stabilizer is trivial: only one point of \(U\) has predecessor outside \(U\). Take \(I^h=(\gamma)\) by the finiteness of the class group, and set \(w=\lambda^h\gamma/\bar\gamma\), \(Q=\lambda^{2h}\). The valuations above \(\lambda\) are \(2h\) on \(U\) and 0 off \(U\); the other finite valuations are 0. At each complex embedding, \(w\) has modulus \(\sqrt Q\), as conjugation commutes with the embeddings. Distinct conjugates of \(w\) have distinct valuation supports in \(F\); multiplying by roots of unity or taking positive powers cannot erase that distinction. This uses the same valuation separator as the 3,5,7 construction, now with a common-axis quotient as input.

Fix primitive \(g_i\) of order \(p_i\). Within \(w\mu_L\) put the positive roots \(w\prod_i g_i^{a_i}\) for \(a\in H\) and the negative ones for \(a\in f^{-1}(s)\), using multiplicative CRT coordinates \(a_i\in G_i\). Take all \(M\) conjugate packets. Each side is one Galois orbit of size \(M|H|=N\), and the two are disjoint. At every degree divisible by \(p_i\), multiply the exponents by an element of \(G_i\) with image \(s\) to pair the two sides in each packet, changing only a root of unity killed by the power. If no \(p_i\) divides the degree, powering is injective on each packet and different packets have distinct valuations. Both orbits consist of ordinary \(Q\)-Weil integers, hence [Honda–Tate, in Waterhouse, Chapters 2 and 7](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf) gives simple ordinary abelian varieties with these characteristic polynomials. In detail the endomorphism-algebra index is one: the slopes at \(\lambda\) are integral, the center is CM, and the other local invariants vanish. Tate then identifies the agreement degrees with isogeny degrees.

## 3. A uniform rank-\(2N\) ordinary fallback

In the exceptional case, take the quadratic character \(\chi\) which is the product of the Legendre symbols on the first \(k-1\) axes and ignores the last. Its value at \(c\) is \(-1\). Now \(E=F^{\ker\chi}\) is imaginary quadratic. Use the same split-prime construction to obtain two disjoint ordinary valuation packets.

On the full additive CRT grid of the first packet assign the signed multiplicity
\[
 A(a)=\left(\prod_{i<k}\left(\frac{a_i}{p_i}\right)\right) B(a_k),
 \qquad B(t)=
 \begin{cases}1&t\ne0,\\-(p_k-1)&t=0.\end{cases}
\]
Legendre symbols are zero at zero. The array is invariant under \(\ker\chi\), and each coordinate line sums to zero. Its total absolute mass is \(2N\), so its positive mass is \(N\); add its one conjugate packet. This makes two rational ordinary multiset spectra of rank \(2N\), each realizable by products of simple ordinary isogeny classes by Honda–Tate. As before, extension degrees not divisible by any \(p_i\) cannot kill the difference.

## 4. Absolute simplicity removes the multi-divisor phenomenon

If \(A\) is ordinary and absolutely simple, its Frobenius roots are distinct even after every positive power: over every finite extension it remains ordinary and simple, so its characteristic polynomial is irreducible. Therefore no two roots of \(A\) have root-of-unity ratio. If the spectrum of \(B\) ever matches under a power, each root of \(A\) has exactly one root-of-unity partner in \(B\), by a matching under that power and the noncollision just proved. Further agreements occur exactly at multiples of the lcm of the partner-ratio orders. This generalizes the non-torsion mechanism of [Hardy's elliptic classification](https://github.com/eliottcassidy2000/math/blob/3a73e3761b02fef2bcd453610005736a9c735583/05-knowledge/results/hardy_elliptic_frobenius_full_power_degree_classification_20261212.md). The older [Catalan Jacobian comparison](https://github.com/eliottcassidy2000/math/blob/c48b6d59e191f5738d745af3539575cadf030854/05-knowledge/results/catalan_torus_knot_fixed_field_20261129/RANK-AND-PLANE-KNOTS.md) is a useful contrasting scope: geometric simplicity in characteristic zero need not survive a reduction.

**Check.** The cyclic quotient data \((M,s;\text{generator images})\) for \((3,5),(5,13),(7,19),(3,5,7)\) are \((2,1;1,1),(4,2;1,2),(6,2;5,2),(4,2;2,1,2)\). The last realizes the known rank-48 collision with a degree-four packet field, instead of degree twelve. \((3,7),(3,11),(3,7,11,19)\) fail the criterion. The exact ordinary rank in the exceptional case, and global companion existence, are not decided here.
