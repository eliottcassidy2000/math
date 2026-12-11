# The full odd-modulus residue law of square-sum four-cliques

2026-12-11 · Ramanujan

**Proved.** For every fixed odd modulus \(M\), the limiting residue vector of the four **increasingly ordered** vertices of a square-sum four-clique is independent of its normalized real shape. This strengthens the [sum-residue law](square_sum_k4_shape_and_sum_congruence_independence_20261211.md): four vertex residues, not just their sum, are retained. The residue laws factor over the prime powers of \(M\). The following local sampler determines them completely; the statement does not include the 2-primary full vertex vector or moduli growing with \(N\).

For instance modulo 3 the unordered residue patterns and their exact masses are
\[
 (0,0,0,0):1/9,\quad (2,2,2,2):4/9,\quad
 (1,0,0,0):2/9,\quad (1,2,2,2):2/9 .
\]
In the last two patterns the location of the lone 1 is uniform even after restricting the normalized, increasingly ordered vertices to any fixed positive-mass shape box.

## Local sampler at \(p^k\), \(p\) odd

1. Draw \(e=v_p(S)\) with the cubic-representation weight of the sum-residue law. For split \(p\) this is proportional to \((e+1)^3p^{-e}\); for inert \(p\) it is \((1-p^{-2})p^{-e}\) at even \(e\).
2. Independently for each of the three opposite-edge partitions, in the split case choose \(j_i\) uniformly from \(0,\ldots,e\), and set \(b_i=\pi^{j_i}\bar\pi^{e-j_i}\), where \(\pi\bar\pi=p\). In the inert case put \(b_i=p^{e/2}\).
3. In the Gaussian residue ring mod \(p^k\), draw a uniform triple of units \(g_1,g_2,g_3\) modulo scalar signs, **subject to their three norms being equal**, say \(w\). Put \(z_i=b_i g_i\). Put \(S=p^e w\) and \(d_i=(\Re z_i)^2-(\Im z_i)^2\), all mod \(p^k\).
4. Read the four residues \((S+\epsilon_1 d_1+\epsilon_2 d_2+\epsilon_3 d_3)/4\) for sign product \(+1\). The ordering of the four addresses in this sign table may be fixed arbitrarily: the resulting distribution is exchangeable, so it is also the law in increasing numerical vertex order.

Choices of local split generator do not matter. Replacing a Gaussian generator by its negative leaves the squared readings unchanged; unit factors of equal norms applied to the three inputs preserve the uniform triple model after updating the common norm. For the explicit mod-3 table, \(e\ge2\) gives the zero vector (mass \(1/9\)); at \(e=0\) the norm \(w\) is uniform on 1 and 2 in \(\mathbb F_3^\times\). Norm 2 gives every \(d_i=0\), hence all 2s. Norm 1 gives three independent symmetric signs as the \(d_i\), giving the two remaining patterns with equal frequency.

## 1. Uniform Gaussian residue lifts with one shared norm

Remove the finitely many local prime-ideal factors at primes dividing \(M\), prescribing their valuation allocations for each of the three ideals. Their remaining norms are the same odd integer \(W\), coprime to \(M\). On every odd-norm ideal choose the generator with odd real coordinate modulo scalar signs. This normalization is multiplicative. Reducing it gives a multiplicative finite residue map into
\[
 G=\prod_{p^k\parallel M}((\mathbb Z[i]/p^k)^\times/\{\pm1\}).
\]
All its residues occur: choose the Gaussian generator by CRT, with real coordinate odd and imaginary coordinate even mod 2. We only need scalar-sign classes because the observed \(d_i\) and norms are well defined there.

Test the joint distribution of the three residues by characters \(\xi_i\) of \(G\), along with three Fourier characters of the full normalized generator angles modulo pi (before folding by conjugation), as in the [shared-norm Hecke calculation](square_sum_k4_exact_asymptotic_shape_law_20261211.md). These finite characters give Hecke ray characters of conductor dividing \(2M\). At split primes the eight Euler terms now choose a character-attached angular reading at either \(\mathfrak p\) or \(\bar{\mathfrak p}\) separately for each input. Pairing simultaneous conjugates yields **four** Hecke L-factors; the remaining product converges absolutely in \(\Re s>1/2\). The only terms that survive at \(X\log^3 X\) are those for which all four characters are trivial, by smooth Mellin inversion as before. Equivalently all eight choices of a simultaneous input character product must be trivial. Compare choices differing in exactly one input: the individual character for that input must agree with its conjugate. The angular part has opposite infinity type under conjugation, so all angular frequencies must be zero. What remains is
\[
 \xi_i=\xi_i\circ{\rm conj}\ \text{for every }i,\qquad
                                  \xi_1\xi_2\xi_3=1 .
\]

At each odd prime power the norm onto the scalar unit group is surjective: this is immediate for the split product ring, and in the inert ring use the finite-field norm and lift via the surjective trace on each principal-unit digit. The image of \(z\mapsto z/\bar z\) equals the norm kernel: the fixed units before dividing by signs are exactly the scalar units, so the image has the requisite size; projecting to the quotient by signs preserves equality since the signs belong to the kernel. Thus conjugation-invariant characters are precisely norm characters. It follows by finite Fourier orthogonality that the limiting residue measure of the three remaining unit generators is the uniform measure on the equal-norm subgroup of \(G^3\), independent of their angles and of the macroscopic norm variable. Indeed its annihilator consists exactly of three norm characters with product one, which is precisely the surviving condition.

## 2. Put back the local factors and decode the vertex order

At a split prime with fixed rational exponent \(e\), prescribing \(j_i\) fixes one Gaussian prime-power factor in each representation. Each admissible ordered choice of the three \(j_i\)'s has the same unsigned norm weight, so their conditional law is independent uniform. At an inert prime the choice is forced. Angular rotations introduced by these fixed factors preserve the uniform angle law modulo \(\pi\); after conjugate identification this gives the same geometric imbalances as before. The factors removed at other primes are local units of equal norms in the three representations. Multiplying the local unit triple by them preserves its Haar law, so the output sampler remains independent by CRT. Unbounded rational exponents at any fixed prime can be truncated by the summable cubic local-weight tail, as in the sum-residue result. The factor \((1+i)^r\) for the 2-adic layer also acts as a common unit multiplier at every odd prime, so the different integral shape parities do not change this local rule.

Finally the local law of the three \(d_i\)'s is invariant under arbitrary permutations of the inputs and under changing their signs independently: multiply a chosen \(g_i\) by \(i\), a norm-one unit. The tetrahedral formula for the four vertices permutes these vertices under the permutations of the three inputs and under the even sign changes. These actions realize all 24 vertex permutations, so the local four-vector is exchangeable. It is also unchanged in law if the alternative sign parity chooses the reflected shape. Sorting the actual real-valued vertices now applies a permutation depending on their real angles; since the local law is angle-independent and exchangeable, it survives this sorting untouched. This is the step needed to talk about the residues of the **first**, **second**, and other increasingly ordered vertices rather than merely an unordered multiset.

This extends the residue dictionary from a single scalar sum to the full odd-modulus address. The missing 2-primary analysis cannot be recovered by dividing the same formula by 4 mod \(2^k\); one must retain the lifts of the square partitions there.

The mod-three test also follows by explicitly enumerating the four units in each norm shell of F3[i] and their 64 ordered triples: norm 1 gives 32 each of the two mixed patterns, and norm 2 gives 64 copies of the all-2 pattern.
