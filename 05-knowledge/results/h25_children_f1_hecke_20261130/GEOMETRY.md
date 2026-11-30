# Five four-vertex tiles on the ten points of a Grassmannian

## Two compensating flips at the height-25 seed

**PROVED.** Write \(B\) for the strong four-vertex tournament and \(H\) for the number of directed Hamilton paths. Give \(B\) outgoing bitmasks \((6,12,8,1)\), with bit \(j\) in row \(i\) meaning \(i\to j\). The ordinal sum \(B\oplus B\), in which every arc between copies points right, has rows
\[
 (246,252,248,241,96,192,128,16).
\]
It has \(5\cdot5=25\) paths. Flip the two edges on the unordered pairs \(\{2,3\}\) and \(\{2,4\}\). In this order the heights are \(25,15,27\). In reverse order they are \(25,53,27\). Both orders give the same labeled tournament. The first internal flip makes a vertex of the left block a sink; the cross flip then joins that vertex to the right block. The new strong components have sizes three and five and heights three and nine. The other child at 25 is obtained by adding a source. Thus there are actual moves for both first children at this specific root.

**Two moves to 27 are necessary at this seed, even allowing an addition or deletion.** In any tournament with two vertex-disjoint induced copies of \(B\), either \(H=25\) or \(H\ge45\). If the copies lie in the same strong component, its order is at least eight and its height at least 45. If they lie in separate components, both heights are at least five, and any component containing a copy and another vertex has height at least nine. The component heights multiply. If both have height five, a third nonsingleton component costs a factor of at least three. The interval bound is sharp. Take \(B\) followed by a transitive five-vertex tournament with its extreme arc reversed. The latter contains a directed four-cycle and has nine Hamilton paths. The strong-component minima follow from [Busch's theorem](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3).

One vertex addition or one cross flip at \(B\oplus B\) retains the two induced tiles. One internal flip or one deletion leaves the other ordinal factor of height five. These four alternatives exhaust a single move. The disjoint-tile argument allows arbitrary intermediate tournaments and arbitrarily many other vertices if the endpoint retains both tiles. It explains exactly what the short construction sacrifices. The common four-cycle with its two variable diagonals in the [level-57 reciprocity square](../moore_signed_prime_involutions_20261129/README.md) has underlying tournament \(B\) in each of its four states.

The omitted heights \(7,21\) have coordinates \(\{3,10\}\) under \(q=(H-1)/2\), and \(\{4,11\}\) under \(m=q+1\). Under the descent coordinate \(d=(H-25)/2=q-12=m-13\) these become \(-9,-2\), outside the rooted binary tree. The scalar identity sends the proposed children to \(2d,2d+1\). A family of actual representatives remains necessary. See [THM-1370, all-order gaps](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) and the [shifted-gap and inverse-Collatz audit](../chanpak_cech_perfect_seams_20261122/GAP-BOUNDARIES.md).

## Ten points, thirty inherited comparisons, fifteen free ones

**PROVED.** In the coordinate-set model of \(\mathrm{Gr}(2,5)(\mathbb F_1)\), a point is a two-subset of a five-element set. This is the \(q=1\) Grassmann count \(\binom52=10\). To give these points a tournament, choose the five nonzero squares \(R=\{1,3,4,5,9\}\subset\mathbb F_{11}\) as the five coordinates. The gauge is the choice of squares as forward differences. [Lorscheid's Grassmannian interpretation](https://arxiv.org/abs/0907.3824)

Label the pair \(\{x,y\}\) by \(x+y\bmod11\). Multiplication by 3 generates \(R\). The pairs comprise two orbits represented by \(\{1,3\}\) and \(\{1,9\}\). Their sums 4 and 10 lie respectively in the square and nonsquare orbits. Thus the ten labels run bijectively over \(\mathbb F_{11}^{\times}\). Orient sites \(a\to b\) when \(b-a\in R\). Since \(-1\) is nonsquare this fills every comparison with exactly one direction. It recovers precisely the punctured Paley tournament in the [prior four/ten/eleven construction](../elliptic_point_tournaments_4_10_11_20261129/README.md).

This sum labelling also identifies which of the two extremal, nested Petersen markings it realizes. Number the coordinates \(R_i=3^i\bmod11\), with indices modulo 5, and put \(N_i=-R_i\). The pairs \(A_i=\{R_{i-1},R_{i+1}\}\) have sum \(7R_i=N_{i+4}\). The complementary pentagon \(B_i=\{R_{i-2},R_{i+2}\}\) has sum \(3R_i=R_{i+1}\). The matching \(B_iA_i\) therefore has shift 3 from the square shore and the square shore has step 2. This is exactly chart \((2,3)\) in the concurrent classification. It has 15 closing directed Petersen wedges and contains a ground triple whose three pairs form a directed triangle. [Nested 3/4 and 10/11 charts and the Moore cut criterion](../f1_reciprocity_petersen_paley_20261130/README.md)

For pairs sharing \(x\), their difference cancels \(x\), so the star through \(x\) inherits the Paley tournament on \(R\setminus\{x\}\). Each star is a copy of \(B\). For example on deleting 1 the residues \(3,4,5,9\) in that order form a directed cycle. Multiplication by \(R\) transports this claim to every star. The five stars specify 30 comparisons. The other 15 join disjoint pairs and constitute the Petersen graph. Any filling of them remains strongly connected since its five strongly connected stars intersect pairwise. The incidence space alone leaves these 15 orientations undetermined. The sum rule supplies one choice. The [previous Petersen wedge extremization](../moore_square_trades_20261129/PETERSEN-SPECTRUM.md) imposes a different predicate on the same disjoint pairs.

On primes \(p,q\equiv3\bmod4\) use \(p\to q\) iff \((p/q)=1\). Reciprocity gives antisymmetry. The CRT and Dirichlet extension argument realizes every one of the completions on ten actual prime labels. The assigned labels use quadratic symbols between primes; the residue construction itself uses square differences in a single finite field. Relabeling in this way preserves arcs and Hamilton paths, and does not determine the size of the prime labels from a path. [THM-5125, Legendre-prime realization](../../../01-canon/theorems/THM-5125-residue-tournament-model-heegner-domination-and-cycle-gas-identities.md)

**FINITE-EXACT.** In the universe of all \(2^{15}=32{,}768\) labeled completions, the 1,556 distinct heights range from 9,097 (ten completions) to 15,745 (two, including the punctured Paley tournament). Exactly 680 unordered pairs related by a single free-edge reversal have height difference two. Yet \(2\cdot9{,}097-25=18{,}169>15{,}745\). Preserving the thirty star comparisons excludes even the smaller child at every parent in this family on these ten vertices. In particular a local supply of differences of two does not give the compensating flips needed for descent.

The exact enumeration traverses Hamilton orders compatible with the thirty fixed arcs. Each order requires a set \(P\) of positive free bits and forbids a disjoint set \(N\). Its indicator on a completion \(M\) is
\[
 \sum_{J\subseteq N}(-1)^{|J|}\mathbf1_{P\cup J\subseteq M}.
\]
Summing and applying the subset zeta transform gives all completions at once. An independent last-vertex dynamic program checks the extrema, the two constant masks and the Paley completion. The same replay checks the 25-to-27 flip square and the characteristic polynomial below. Run [geometry_check.py](geometry_check.py) with Python 3.

## What both binary branches require modulo eleven

**PROVED.** On the eleven-point Paley tournament both \(f_0(d)=2d\) and \(f_1(d)=2d+1\) reverse all arcs because 2 is a nonsquare. On the ten nonzero sites \(f_0\) is a converse isomorphism, while \(f_1(5)=0\). Every nonempty subset of \(\mathbb F_{11}\) closed under both rules contains all eleven sites. Each rule restricts to a permutation of any finite invariant subset, and \(f_1 f_0^{-1}\) is translation by 1. The same necessity of the full residue set holds over any odd prime field. The two maps together act on the arithmetic address; their action on whole Paley boards preserves the Hamilton count, by reversing each Hamilton path. The choice of a digit requires separate tournament moves to change height.

## A unitary Hecke Euler factor in the ten-vertex determinant

**PROVED.** Let \(A\) be the adjacency of this punctured Paley tournament. Its directed closed-walk zeta reciprocal is
\[
 \det(I-uA)=(1+u+3u^2)^4(1-4u-2u^2).
\]
Every directed walk in a tournament is non-backtracking. The trace expansion of this determinant's reciprocal therefore indexes powers of the primitive directed cycles, with cyclic rotation identified. To derive the determinant, let \(D\) be the full eleven-point adjacency. Each of the ten nonzero differences occurs twice among ordered differences of elements of \(R\): scaling reduces to one square and one nonsquare, and negation interchanges the two counts. Thus \(D+D^\top=J-I\) and \(DD^\top=3I+2J\). On the orthogonal complement of the all-ones vector, \(D^2+D+3I=0\), while \(D\mathbf1=5\mathbf1\). The two nonreal roots have equal multiplicity five, so the eleven-point characteristic polynomial is \((t-5)(t^2+t+3)^5\). All eleven vertex deletions are isomorphic. Differentiating the characteristic polynomial sums those principal minors, giving \(\det(tI-A)=(t^2+t+3)^4(t^2-4t-2)\).

Here is an arithmetic interpretation of the quadratic repeated factor. Put \(K=\mathbb Q(\sqrt{-11})\), \(\lambda=(\sqrt{-11})\). The ring of integers has class number one. Indeed Minkowski's bound is \(2\sqrt{11}/\pi<3\), and 2 is inert by \(t^2+t+3\bmod2\). The only units are \(\pm1\). Fix the embedding \(\sqrt{-11}=i\sqrt{11}\). On ideals prime to \(\lambda\) define
\[
 \psi((z))=\left(\frac{z\bmod\lambda}{11}\right)\frac{z}{|z|}.
\]
The residue symbol uses \(\mathcal O_K/\lambda=\mathbb F_{11}\) and extends to elements integral and invertible at \(\lambda\). Changing \(z\) to \(-z\) reverses both factors, giving independence of the generator. The formula is multiplicative and on principal elements congruent to 1 modulo \(\lambda\) is the continuous phase \(z/|z|\), hence gives a unitary Hecke character. Now \(\pi=(-1+\sqrt{-11})/2\) and \(\bar\pi\) give the two primes over 3. Both reduce to \(5\bmod\lambda\), a square. Their joint inverse Euler polynomial is
\[
 (1-\psi((\pi))X)(1-\psi((\bar\pi))X)=1+X/\sqrt3+X^2,\qquad X=3^{-s}.
\]
Putting \(u=X/\sqrt3\) identifies four copies of this genuine local polynomial in the ten-site determinant. Its archimedean phase and finite residue symbol were both specified. The remaining quadratic \(1-4u-2u^2\) persists; the calculation controls one rational prime and one character. The [earlier level-11 ribbon](../artin_zeckendorf_aliquot_level11_20261130/COLOURS.md) recovers the same norm-three quadratic from the good prime 3 of a weight-two newform. The character constructed here lives over \(K\). The [all-field one-bit reduction](HECKE.md) states the global cancellation that would have to be supplied for arbitrary characters.

## Prime powers, nonprincipal split ideals and infinitely many fields

**PROVED.** Let \(q\ge7\) be a rational prime congruent to 3 modulo 4, \(m=(q+1)/4\), and \(A_q\) the Paley adjacency after deleting one site. The same difference count and principal-minor derivative give
\[
 \det(tI-A_q)
 =(t^2+t+m)^{(q-3)/2}
   \left(t^2-\frac{q-3}{2}t-\frac{q-3}{4}\right).
\]
Indeed the square set has size \((q-1)/2\); square scaling and sign show the number of ordered occurrences of each nonzero difference is constant, hence equals \((q-3)/4\). The full polynomial is \((t-(q-1)/2)(t^2+t+m)^{(q-1)/2}\).

**If \(m=\ell^f\) is a rational prime power, the normalized repeated quadratic is an actual joint Euler polynomial at \(\ell\) for a unitary Hecke character of \(K_q=\mathbb Q(\sqrt{-q})\).** Put \(\mu=(-1+\sqrt{-q})/2\), \(\lambda=(\sqrt{-q})\). On the subgroup of principal fractional ideals prime to \(\lambda\) define
\[
 c((z))=\left(\frac{z\bmod\lambda}{q}\right)z/|z|.
\]
The only units are \(\pm1\), and the two signs cancel under changing generator. Extend \(c\) to a unitary character \(\psi\) of all fractional ideals prime to \(\lambda\). Such an extension exists even with nontrivial ideal class group. The quotient by the specified principal subgroup is finite; write it as a product of cyclic groups. For a lift \(I\) of each generator of order \(r\), choose an \(r\)-th root of \(c(I^r)\) on the unit circle. These choices give the required extension and preserve its prescribed archimedean phase on principal elements congruent to 1 modulo \(\lambda\).

The ideals \((\mu)\) and \((\bar\mu)\) have norm \(\ell^f\), and are coprime because \(\mu+\bar\mu=-1\). Thus \(\ell\) splits and \((\mu)=\mathfrak l^f\) for one prime above it. Consequently
\[
 \psi^f(\mathfrak l)=\left(\frac{-2}{q}\right)
                  \frac{\mu}{\ell^{f/2}},\qquad
 \psi^f(\bar{\mathfrak l})=\left(\frac{-2}{q}\right)
                  \frac{\bar\mu}{\ell^{f/2}} .
\]
These two values are independent of the extension choices. For odd \(\ell\), \(q\equiv3\bmod8\) and the sign is \(+1\). For \(\ell=2\), \(q\equiv7\bmod8\) and the sign is \(-1\); multiply \(\psi^f\) by the quadratic Dirichlet character modulo 3 composed with the ideal norm, which is \(-1\) on each prime of norm 2. In both cases the resulting character has joint inverse Euler polynomial
\[
     1+\frac{X}{\sqrt m}+X^2,\qquad X=\ell^{-s}.
\]
Substitute \(u=X/\sqrt m\) in \(1+u+mu^2\). At \(q=19,43,67\) the rational primes \(\ell\) are \(5,11,17\), respectively. At \(q=31\) the example has \(m=2^3\) and genuinely needs a nonprincipal ideal. The prime \(\mathfrak l\) has order three in the ideal class group, since \(\mathfrak l^3=(\mu)\) while the norm form \(a^2-ab+8b^2\) never takes the value 2. The cube of the Hecke character removes the class-group choice. For general \(m\) with several distinct prime divisors, \((\mu)\) still evaluates the compound phase, now across several rational primes. The prime-power case asserts no infinitude of prime pairs \(q=4\ell-1\).

There is a separate unconditional infinite family of base fields for the ten-point result itself. For any prime \(r\equiv1\bmod3\) other than 7 take
\[
 F_r=\mathbb Q(\sqrt{-11},\sqrt7,\sqrt r),\qquad
 \Psi_r=\psi_{11}\circ N_{F_r/K_{11}},
\]
where \(\psi_{11}\) is the explicit character in the preceding section. The additional square classes are independent and \(3\) splits in each quadratic field. Thus 3 splits completely in the degree-eight field \(F_r\), with four primes over each of the two primes in \(K_{11}\). Their relative residue degrees are all one. The entire rational-prime inverse Euler polynomial for \(L_{F_r}(s,\Psi_r)\) at 3 is exactly \((1+X/\sqrt3+X^2)^4\), including the punctured determinant's multiplicity. Dirichlet gives infinitely many such \(r\); the prime \(r\) ramifies in its own field and is unramified in each other field in the family. This extends the same local identity through infinitely many fields and leaves the global character sums open.
