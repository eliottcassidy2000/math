# Four small prime controls, the decimal quartet, and the tournament sign gate

**Proved:** for every fixed valuation profile at \(2,3,5,7\), the sign of the leading signed proper-divisor weight is a single exact Boolean gate. The decimal wheel at the same four primes has three surviving decade lanes; a mark commuting with that wheel identifies two actual ideal classes of \(\mathbb Q(\sqrt{-5})\). The small-prime quartet and the first two full prime decades realize three distinct tournament responses to one reciprocity edge switch. The first two sign readers agree in their \(10{:}6\) census but need a genuinely nonlinear comparison.

Inherit [the four-prime primorial exploration](../../../04-computation/understand_2357_s90bl.py), [prime-gap graft wheels](../session243_prime_gap_bridges_20261110/constructions/PROOF.md), [local prime sieve tournaments](../../../07-reflections/number-theory-tournament-carriers-s651.md), [the dyadic proper-divisor boundary](../signed_proper_divisor_dyadic_boundary_20261209/README.md), the concurrent [mod-20 cofactor transport](../prime_ending_divisor_transport_20261209/README.md), [the 16 order-five binary cut decks](../ferrers_reciprocity_aliquot_decimal_shtuka_20261209/README.md), and [the two-controlled-minor ideal repair](../ternary_parent_signed_cofactor_shtuka_20261209/README.md). The role of 7 in \(\varphi(210)=48\) and in the decimal sieve is not the same as its role in the proper-divisor sign threshold.

## 1. All valuation profiles, not just odd versus even

Use square roots \(M\) with \(M^2=AB\), weight each \(A\) by \(A\), remove the full divisor, and mark its sign by \(\chi(A)=\chi_4(\operatorname{oddpart}A)=\chi(B)\). For fixed \(v_p(M)=a\), the normalized local factor in the leading signed total **before** the full divisor is removed is
\[
 L_{p,a}=\sum_{e=0}^{2a}(\chi(p)/p)^e
\]
where \(\chi(2)=+1\). This comes from writing the complementary divisor \(B\) and dividing the weight by \(M^2\). At an unrestricted prime, the conditional distribution of \(a\) in the leading \(M^2\) mass is \((1-1/p)p^{-a}\), giving the mean factor
\[
             L_p=\frac{1+\chi(p)/p^2}{1-p^{-3}}.
\]
For any finite set of fixed valuations the remaining factors are unchanged. One can justify the leading limit without an independence heuristic: take a finite cofactor \(B=uv^2\), with \(u\) squarefree, so \(uv\mid M\) is necessary and sufficient. The finite valuation restrictions and \(uv\mid M\) are literal congruences and intersect by CRT. After normalizing by the quadratic mass of the chosen family the cofactor contributions are bounded by a fixed constant times \(1/(u^2v^3)\), a summable majorant. Equivalently, for primes outside the fixed set simply reject cofactors sharing factors with its primorial and account for the fixed local factors separately. This proves the product and the tail exchange. The removed full divisor subtracts exactly 1 from the signed constant.

For \(a_2,a_3,a_5,a_7\) fixed, the constant before subtraction is
\[
 P(2-4^{-a_2})L_{3,a_3}L_{5,a_5}L_{7,a_7},\qquad
 P=\frac7{10}\frac{\zeta(3)L(2,\chi_4)}{(3/4)\zeta(4)}
             \frac{13}{12}\frac{62}{65}\frac{57}{56}.
\]
The first factor without the last three rational corrections is the odd-root signed constant; \(L_3=12/13,L_5=65/62,L_7=56/57\). For \(M\) coprime to 210 the remaining constant is \(P=0.998645\ldots\), **just below** one. The replay proves \(0.998<P<0.999\) using rational sum/remainder bounds, not numerical guessing.

All thresholds now follow from simple geometric-series inequalities:
* If \(M\) is even, the factors are bounded below by \(7/4,3/4,1,7/8\) respectively. Their product times \(P\) exceeds 1.
* If \(M\) is odd and divisible by 3, \(L_{3,a_3}\le7/9\). Together with \(L_{5,a_5}\le5/4\) and \(L_{7,a_7}\le1\) the constant is below 1.
* If \(M\) is odd and \(3,5\nmid M\), the constant is at most \(P<1\).
* If \(M\) is odd, \(3\nmid M\), and \(5\mid M\), the conditional constant is bounded below by \(P(31/25)(7/8)>1\).

Therefore the full sign law for every such fixed profile, with no upper bound on the four valuations, is
\[
 \boxed{\text{positive signed proper weight}
          \quad\Longleftrightarrow\quad
         2\mid M\quad\text{or}\quad(3\nmid M\text{ and }5\mid M).}
\]
We mean the sign of the leading aggregate on that stratum, not the sign for each individual root. The prime 7 matters for the margin and for the decimal wheel; it provably cannot change this sign gate. In particular, the broad odd-root result (59.06% negative proper weight) contains a positive subfamily. The switch is not Gaussian cancellation around an arbitrary cutoff: it is crossing the one omitted full-divisor term after multiplying concrete local factors. The even-root average of 22.24% can be further resolved: at \(a_2=1\) the negative fraction is \(23.2793\ldots\%\), at \(a_2=2\) it is \(21.5915\ldots\%\), and it decreases to about \(21.144\%\). These follow from substituting \(2-4^{-a}\) into the odd-root unsigned and signed constants, before subtracting 1. The whole profile law fixes \(a_2,a_3,a_5,a_7\); these last percentages fix only \(a_2\).

An extra cutoff check: for the family with fixed valuations at the first four primes and a general divisor power \(A^w\) with \(w\to\infty\), the sign of the offset eventually comes from the **smallest eligible cofactor prime** \(p_*\) (not forbidden at valuation zero). Its local deviations start with \(\chi(p_*)p_*^{-w}\) if its positive valuation is fixed, or \(\chi(p_*)p_*^{-1-w}\) if it is unrestricted. All later terms are \(o(p_*^{-w})\) by the convergent prime-power tails. Thus numerator-last-digit pattern, root parity, and choice of weight parameter are three different carriers. None should silently stand in for another.

## 2. Why the four last digits are a real arithmetic quotient and why 10 is special

For any prime \(p>5\), write \(p=10t+r\) with \(r\in\{1,3,7,9\}\). Put \(\chi_5(p)=(p/5)\). Directly on the four representatives,
\[
 \chi_4(r)=\chi_5(r),\qquad
 \boxed{\chi_4(p)\chi_5(p)=(-1)^t.}
\]
The least digit tells \(\chi_5(p)\), while one extra tens-parity bit restores \(\chi_4(p)\). Thus mod 20 is the smallest refinement **by a multiple of 10** supporting both native decimal ending and all its missing dyadic signs. The four residues \(1,3,7,9\bmod20\) form the subgroup \(\langle3\rangle\), whose cycle goes \(1\to3\to9\to7\to1\); the odd decades are its other coset, not another copy with the same signs. Uniformity of individual prime endings follows from the prime number theorem for progressions. Within each ending the two tens-parity classes are equidistributed among primes in the limit. Thus there is conditional perfect correlation of \(\chi_4,\chi_5\) in each decade parity, but no such correlation in the pooled single-prime population. This says nothing about independence of *consecutive* endings; for that quite different question see [Lemke Oliver–Soundararajan](https://arxiv.org/abs/1603.03720).

There is a short classification behind the representative identity. Let the radix be \(2p\) for an odd prime \(p\). Read \(\chi_4\) on the least positive unit representatives. This reading is a character of the radix unit group **only** for \(p=3,5\): for 6 it is trivial, for 10 it is the Legendre character mod 5. For \(p\ge7\), choose the unit \(b=p-2\), and multiply by 3. Then \(2p<3b<4p\), so one radix subtraction flips the mod-4 character, defeating multiplicativity. This identifies the decimal transfer as special in a precise family of bases.

The associated Artin read is also explicit: Frobenius on \(\mathbb Q(\zeta_{20})\) sends \(\zeta_{20}\) to \(\zeta_{20}^p\). Restriction to \(\mathbb Q(i,\sqrt5)\) keeps the two quadratic bits, but collapses two of the endings in each \(\chi_5\) class. The full ending can be kept by a marked order-four character on \((\mathbb Z/5)^\times\); taking just its real trace loses the distinction between \(i\) and \(-i\). This is the finite, marked reciprocity object in this example, not an absolute-shtuka claim.

## 3. The 210 wheel selects three lanes, and one lane shows an ideal-class obstruction

Ask for all four candidates \(10t+1,10t+3,10t+7,10t+9\) to avoid \(2,3,5,7\). The mod-3 condition is \(t=1\bmod3\), while mod 7 allows \(t=1,3,5\bmod7\); mod 2 and 5 hold automatically. The three surviving decade lanes are
\[
                    t=1,10,19\pmod{21}.
\]
The first representatives give exactly the full prime decades \(11,13,17,19\), \(101,103,107,109\), and \(191,193,197,199\). Going \(t\mapsto t+21\) preserves this wheel but flips the mod-20 character, so the marked wheel has period 42 in the decade coordinate, or 420 in the number coordinate, with two sheets per lane. This is a finite sieve test and its three small witnesses, not an infinite prime-quadruplet result. For larger primes outside \(2,3,5\), the four forbidden shifts are distinct, but admissibility is much weaker than infinitude.

For **even** \(t\), all four candidates are split primes of \(K=\mathbb Q(\sqrt{-5})\) if prime: the character \((-20/p)=\chi_4(p)\chi_5(p)=+1\). For odd \(t\) they are inert. The even-t quartet has a second distinction **inside** the splitting class. The reduced forms of discriminant \(-20\) are \(x^2+5y^2\) and \(2x^2+2xy+3y^2\), so its class group has order two. The first form is the principal norm; the other gives the nonprincipal class. Modulo 5 the first form has residue \(x^2\), while the second is \(2(x+3y)^2\), so one distinguishes the two classes on the split prime addresses by \(\chi_5\). Thus:
\[
 \begin{array}{c|c|c}
 p&\text{representation}&\text{prime ideal class}\\\hline
 101&9^2+5\cdot2^2&1\\
 103&2\cdot2^2+2\cdot2\cdot5+3\cdot5^2&\text{nonprincipal}\\
 107&2\cdot5^2+2\cdot5\cdot3+3\cdot3^2&\text{nonprincipal}\\
 109&8^2+5\cdot3^2&1
 \end{array}
\]
The Hilbert class field is \(\mathbb Q(i,\sqrt5)\): the three quadratic discriminants are \(-4,5,-20\), with product \(400=(-20)^2\), so the relative quadratic extension over \(K\) is everywhere unramified, and the class number is two. This permits a concrete earlier determinant-line test. An ideal above 103 or 107 does **not** have one exact primitive generator over \(K\); its inverse class has least ideal norm 2, since the ideal over 2 is nonprincipal and norm 1 is principal. Pair the two nonprincipal classes and the class cancels. For example
\[
                 103\cdot107=96^2+5\cdot19^2=21^2+5\cdot46^2.
\]
This is a real determinant-ideal distinction given the **same** four decimal endings, not a claim that a multiplication of primes creates a specific tournament sum or that the scalar phase controls individual section heights.

## 4. Three different tournament responses to one reciprocity edge

For any ordered list of distinct primes, store \((p_i/p_j)\) for \(i<j\) to orient the edge, extending antisymmetrically by definition. In a second board instead read \((p_j/p_i)\) on each upper-triangular entry, keeping the vertex order fixed. For 2 use the Kronecker supplement; \((2/p)=(p/2)\). Thus the two boards differ precisely at pairs of odd primes both \(3\bmod4\), independent of all other entries. This is **not** full converse and is not the assertion that the Legendre matrix already is antisymmetric at every pair.

Each of the following quartets has exactly one such pair. The Hamilton path counts of the two boards show all three qualitative behaviors:
\[
 \begin{array}{c|c|c}
 \text{ordered quartet}&\text{single edge switched}&(H_{\rm upper},H_{\rm reverse\ read})\\\hline
 2,3,5,7&3,\ 7&(5,5)\\
 11,13,17,19&11,\ 19&(5,3)\\
 101,103,107,109&103,\ 107&(3,1).
 \end{array}
\]
The active pair in an even decade is the nonprincipal pair of split prime ideals in section 3, and in an odd decade it switches to the other two physical endings. The raw value of that one edge and the global Hamilton response are not predicted by the last digit alone. One can prove exact freedom with a separated-scale construction: fix earlier primes different from 2 and 5 and choose a new prime in any prescribed unit class mod 20. By quadratic reciprocity each desired comparison with an earlier prime specifies a half-set modulo that earlier prime, independently. CRT and Dirichlet supply primes meeting all those requirements, and the fixed-modulus prime number theorem gives equal asymptotic proportions for the \(2^k\) sign vectors in that ending class when the earlier primes are fixed. This does not prescribe four primes in one short decade, or assert uniformity in moduli growing with all the primes together.

## 5. A two-gate repair for the coincident \(10{:}6\) census

Take the indicators \((a,b,c,d)=([2\mid M],[3\mid M],[5\mid M],[7\mid M])\). The sign gate from section 1 is positive on ten of its sixteen Boolean inputs:
\[
 F=a\ \mathrm{OR}\ ((1-b)c)=a+c+ac+bc+abc\quad(\mathbb F_2).
\]
In a different chart, the [order-five tournament binary cut deck](../ferrers_reciprocity_aliquot_decimal_shtuka_20261209/README.md) has 16 row-parity reports (four free bits, since their fifth bit is the parity of the first four). Its positive Gauss-sum condition is exactly that **two** of the five parities are odd. On the first four bits this is weight 1 or 2, whose Boolean polynomial is
\[
 Q(x)=\sum_{i=1}^4x_i+\sum_{i<j}x_i x_j.
\]
It also has ten positive states. These are **ten of the sixteen parity decks**, not the ten merged isomorphism/converse classes. Neither should be conflated with the prior 39-state guarded-load interface.

No affine relabeling can identify these signs: algebraic degree is affine invariant, and the degrees are 3 and 2. There is, however, a minimal small reversible repair in a precise model. Start with the affine calibration on bit masks whose columns are \(1,4,6,13\) and whose offset is 8 in low-first bit coordinates. Then do \(d\leftarrow d+ac\), followed by \(a\leftarrow a+bd\) with the updated \(d\). Evaluating \(F\) on the result gives \(Q\) exactly, on all sixteen inputs. Each extra operation is a Toffoli gate (add the product of two bits to a third). Allowing arbitrary free affine maps does not make one gate sufficient: up to the free affine maps, one such gate is \(x\mapsto x+v\ell_1(x)\ell_2(x)\), with \(v\ne0\), independent linear parts of the two affine forms, and both linear parts vanishing on \(v\). There are \(15\binom72 4=1260\) descriptions to check. The exact replay finds none making \(F\) quadratic with nonsingular polar form, whereas \(Q\) has nonsingular polar form. Thus two nonlinear gates suffice and one fails. This is a comparison of calibrated signing functions, **not** a lift of adjacency or a tournament automorphism.

The \(10{:}6\) coincidence is useful precisely because the test can reject the simple identification and exhibit the missing nonlinear information. We get a concrete four-prime sign law and two character bits for arithmetic transfer, rather than a pattern match based on the number of nodes or last digits alone.

Replay: node replay.cjs.
