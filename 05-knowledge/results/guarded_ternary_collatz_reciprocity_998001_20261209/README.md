# The \(3s+1\) guard, the \(3\!-\!4\!-\!5\) reciprocity clock, and the 998001 seam

**Proved:** one ternary address has reversible guarded Fibonacci and legal finite Collatz realizations; its square-divisor reciprocity sign has an exact four-phase transfer; weighting that transfer by the Collatz slopes produces \(4+3i\) and cancellation \(5/7\) per direction. The 998001 divisor box cuts a \(27\)-state chart to 21; the exact tournament census shows what this favorable compression retains **and** which extra phase is needed. An escape rule covers the literal 998001 trajectory without pretending it starts in the guarded alphabet.

This uses the [exact 64-path phase reports](../aliquot20_base9_tournament_phase_decoder_20261209/README.md), the [reversible 64-to-27 seam quotient at 65](../squaresum_prime_ports_ferrers_65_20261209.md), the [two-direction Fibonacci register](../second_orientation_petersen_65_20261209/README.md), [Ferrers loss and ternary lifting](../zeckendorf_ferrers_ternary_double_carry_20261208/README.md), [998001's reciprocal carry operator](../decimal_998001_composable_carry_operator_and_proof_forge_20261209.md), [aliquot 220/820](../aliquot_220_820_double_null_log_zeta_20261209.md), and [finite Collatz reflection transport](../sixtyfive_double_orientation_moore_square_covers_20261209/COLLATZ_REFLECTIONS.md). The new transfer is not obtained by declaring the ten merged tournament nodes to be Ferrers states.

## 1. An exact central embedding, including the reversible Fibonacci chart

For \(s\) ternary digits \(d_j\in\{0,1,2\}\), put the binary representation \(00,01,10\) of each \(d_j\) into positions \(3j,3j+1\) (low bit first), put a guard zero in position \(3j+2\), and use a final independent mark \(\delta\in\{0,1\}\) at position \(3s\). The length is \(3s+1\), and every such code is a legal no-adjacent-ones Fibonacci word, including the final mark. The integer binary address
\[
 C_s(d,\delta)=\delta\,8^s+\sum_{j=0}^{s-1}d_j8^j
\]
is an injective code, **not** the integer represented by that Fibonacci word. The side-switch \(d_j\mapsto2-d_j\) fixes the marked slot and the central digit 1. Insert 1 at the low end: \(C\mapsto 8C+1\), a literal affine embedded copy. For the two-coordinate Fibonacci read \(V=(\sum b_jF_{j+2},\sum b_jF_{j+3})\), the same operation is
\[
 V\longmapsto A^3V+(1,2),\qquad A(x,y)=(y,x+y).
\]
The two-coordinate map is exactly invertible on its image, also over any finite modulus. For a square \(N=\prod p_j^2\) the digit is the multiplicity of \(p_j\) in the chosen divisor \(u\); the complementary side \(N/u\) sees \(2-d_j\). Inserting a central prime \(q\) extends \(N\) to \(Nq^2\), sends \((u,v)\) to \((qu,qv)\) and preserves \(u/v\). The full three slices put new weights \(1,q,q^2\) on each old divisor. Thus the embedding keeps both directions before summation, while \(\sigma(Nq^2)=(1+q+q^2)\sigma(N)\) is the sum after forgetting the placements.

## 2. Evaluate the same word as a Collatz chart

Use the shortcut update \(T(x)=x/2\) if even, \(T(x)=(3x+1)/2\) if odd, read bits in execution order, and do **not** confuse those parity bits with the binary digits of the starting integer. The elementary parity-cylinder bijection says a word of length \(k\) gives exactly one start residue modulo \(2^k\): its affine formula \(T^k(x)=(3^m x+b)/2^k\) has odd leading numerator, and appending a bit distinguishes the two lifts by the next output parity. Our guarded letters give:

| \(d\) | In execution order | Legal input mod 8 | Output |
|---|---|---:|---|
| 0 | 000 | 0 | \(x/8\) |
| 1 | 100 | 5 | \((3x+1)/8\) |
| 2 | 010 | 2 | \((3x+2)/8\) |

These are contracting on every positive legal input. Each word occupies one input cylinder modulo \(8^s\). The final marked bit gives one refinement modulo \(2\cdot8^s\) for each choice of its value. With both mark choices there are exactly \(2\cdot3^s\) congruence classes, and density \((3/8)^s\), not coverage of all seeds.

**Keep the missing direction exactly.** A fixed word with \(m\) odd entries sends one full input progression to an output progression of step \(3^m\): advancing input by \(8^s\) advances output by \(3^m\) (with the marked bit the two steps are \(2\cdot8^s,3^{m+\delta}\)). For a specified terminal \(y\), the one-letter reverse possibilities are \(8y\) always, \((8y-1)/3\) only for \(y=2\bmod3\), and \((8y-2)/3\) only for \(y=1\bmod3\). They are automatically in their correct forward cylinders. In particular the two odd-slot letters **cannot both** occur as one-step predecessors of the same terminal integer. At Haar-random \(y\in\mathbb Z_3\), each word's output cylinder has measure \(3^{-m}\), so the expected number of length-\(s\) guarded predecessors is exactly \((1+2/3)^s\). This is a measured inverse-fiber law, not a convergence result. The Ferrers complement cannot be implemented by an affine conjugacy of the three forward maps: it exchanges two different slopes. A valid dictionary has to carry the congruence conditions, not merely move the names of the branches.

**Repair one hot seam.** Keep the three original cold letters. If the next three-bit block is any of the other five, admit it only together with the following \(000\). There is no parsing ambiguity. For every such six-step tile the output is at most \((27x+19)/64<x\) for positive \(x\); this uses the globally largest three-bit word \(111\). At a final marked bit equal to 1, the same last-tile bound gives at most \((81x+121)/128<x\) for \(x\ge3\). For a cold last tile the corresponding bound is \((9x+14)/16<x\) for \(x\ge3\). The seed 1 cannot start a tile, and the length-four cycle at 2 is the small equality exception. The number of accepted unmarked words of length \(3s\) now obeys \(a_s=3a_{s-1}+5a_{s-2}\), \(a_0=1,a_1=3\); this enlarges the finite proof system but still does not cover all parity histories. An infinite allowed grammar gives a 2-adic address, not a positive integer that follows all the complete contracting tiles forever.

The actual shortcut history of \(998001\) begins
\[
 101\;000\;000\mid1,
 \qquad T^{10}(998001)=\frac{27\cdot998001+533}{1024}=26315 .
\]
The **first** three-bit block grows, \((9x+7)/8\); the paired tile \((9x+7)/64\) descends. Thus the guard plus one explicit escape really handles this seed; labeling it cold would erase the very carry we need to explain.

## 3. The actual reciprocity law on the square-divisor box

A full Jacobi symbol of \(u\) against \(v\) can be zero on this box. Do not use it. Retain the **cross-prime** product with each diagonal prime omitted:
\[
 J(d)=\prod_{i\ne j}\left(\frac{p_i}{p_j}\right)^{d_i(2-d_j)}
\]
for distinct odd primes \(p_i\). If \(m\) counts the central coordinates \(d_i=1\) at primes \(p_i\equiv3\bmod4\), then quadratic reciprocity gives exactly
\[
                         J(d)=(-1)^{\binom m2}.
\]
Indeed \(2-d_j\equiv d_j\bmod2\), so the two directed cross-prime factors pair by reciprocity; only a pair of selected \(3\bmod4\) primes contributes \(-1\). The signs lost by collapsing a generic \(u,v\) Jacobi symbol are now explicit. Central insertion at a new \(3\bmod4\) prime changes \(J\) by \((-1)^m\); central insertion at a \(1\bmod4\) prime changes nothing. Thus \(m\bmod4\) is the complete phase for repeated central insertion, just as the \((p-1)/2\)-by-\((q-1)/2\) Gauss rectangle is transposed with its cell-count parity retained. The symmetry of this particular sign under \(d\mapsto2-d\) is exact. It does **not** refer to the unresolved law for unweighted prime distributions.

This gives a tensor product formula for every multiplicative choice of digit weights \(w_{i,d}\). For an active prime \(p_i\equiv3\bmod4\) use \(w_{i,0}+w_{i,2}+i\,w_{i,1}\); for an inactive prime use the real sum \(w_{i,0}+w_{i,1}+w_{i,2}\). Take the product, multiply by \(1-i\), and take its real part. The identity is \(\operatorname{Re}((1-i)i^m)=(-1)^{\binom m2}\). In particular:
* Unit weights give the active factor \(2+i\) versus unsigned 3.
* Divisor weights \(w_{i,d}=p_i^d\) give the active factor \(1+p_i^2+i p_i\), an exact signed analogue of the ordinary aliquot divisor sum (subtract \(N\) to omit the top divisor, whose sign is positive).
* **Collatz slope weighting** uses \(1,3,3\) divided by 8. The active factor is \((4+3i)/8\), the inactive factor \(7/8\). If \(r\) of the \(s\) coordinates are active, the signed/unsigned weighted ratio is
\[
       \frac{\operatorname{Re}((1-i)(4+3i)^r)}{7^r}.
\]
So the \(3\!-\!4\!-\!5\) triangle appears as the length of the **actual transfer**, with absolute decay at most \(\sqrt2(5/7)^r\), not as an imported triangle drawing. The signed slope sum in the all-active case before division by \(8^s\) satisfies \(U_0=1,U_1=7\), \(U_{s+2}=8U_{s+1}-25U_s\). These are sums of affine coefficients over guarded words, not sums over arbitrary Collatz orbits, and the estimate does not include the distribution of prime values in those words.

## 4. 998001 gives the 21-state Ferrers cut and a new aliquot clock

\(998001=999^2=3^6\,37^2\). The seven possible exponents of 3, centered at 3, are represented as \(a+3b\), \(a,b\in\{-1,0,1\}\), except for \((a,b)=(1,1),(-1,-1)\). The \(37\)-exponent gives an unrestricted third ternary coordinate centered at 1. Thus **21 of 27 states survive**; side exchange is simultaneous negation and fixes the all-central address. On the binary six-bit load atlas a ternary triple has weight \(\prod_j\binom2{d_j}\); those two corners times the free third coordinate remove **eight**, leaving 56 binary presentations. In the original divisor box each survivor counts once. In particular the two digits of the exponent of 3 are not two independent \(3\bmod4\) primes: treating them as such would invent a reciprocity sign. The actual cross-prime sign for 998001 is trivial because 37 is \(1\bmod4\).

Its ordinary divisor and aliquot sums are exact:
\[
 \sigma(998001)=1093\cdot1407=1093\cdot3\cdot7\cdot67=1537851,
 \qquad s(998001)=539850=2\cdot3\cdot5^2\cdot59\cdot61.
\]
The 998001 reciprocal trick is a separate observable of the same denominator. The compatible-window carry law in the [composable reciprocal lift](../decimal_998001_composable_carry_operator_and_proof_forge_20261209.md) retains the quotient of a whole printed window. The present Ferrers cut instead retains prime exponents. No unmarked decimal-digit function is asserted to read an integer's divisor box.

There is an actual aliquot layer clock at this denominator. Write \(m=998001\) and add a prime \(p=1+8r\) not dividing \(m\); multiplicativity gives
\[
 W=\frac{s(mp)-(m+2s(m))}{16}=269925r,\qquad m+2s(m)=2077701.
\]
Transport the **prime residue** by \(p\mapsto9p\), not the prime as an integer. Then \(r\mapsto9r+1\) and \(W\mapsto9W+269925\). Since \(269925\equiv37\bmod64\) this clock is exactly \(W\mapsto9W+37\bmod64\); it visits all 64 phases, and more generally has a single cycle at each power-of-two modulus. Indeed \(F^k(W)-W=(9^k-1)(8W+269925)/8\) has 2-adic valuation \(\nu_2(k)\). This is the denominator-specific analogue of the [aliquot-20 clock](../aliquot20_base9_tournament_phase_decoder_20261209/README.md), not raw aliquot iteration. The prime can be selected anew in a prescribed residue, as in the earlier clock. The code and the roles of 37 are exact; no causal explanation is inferred from their matching numerical label alone.

## 5. Why “64 tilings, 27 ternaries, 10 merged nodes” needs a small sidecar

Take the order-five fixed increasing Hamilton path. Index the six free arcs in lexicographic order
\[
 (0,2),(0,3),(0,4),(1,3),(1,4),(2,4).
\]
The merged node is isomorphism class up to full converse, exactly as for the old 64-to-10 metagraph. Collapse any of the 15 possible pairings of the six bits to its three loads. A commuting dictionary to the ten nodes would require the node to be constant in each of the 27 fibers; none of the 15 pairings does that.

An exact census instead gives a sharp small repair. The unique minimum joint interface \((\text{loads},\text{merged node})\) has **39 states** and uses the reversal pairing
\[
                   (0,5),(1,4),(2,3)
\]
of bit indices. Eleven load vectors are ambiguous, and at most three node labels occur over any one. To see what is lost in the central case, retain one physical side bit of each pair, \((a,b,c)\). At load \(111\), the node has Hamilton count
\[
 9\text{ of one particular isomorphism type if }a+b+c\text{ is even};\qquad
 13\text{ if odd and }c=0;\qquad
 5\text{ if odd and }c=1.
\]
Thus the parity of the three side bits plus **one conditional bit** at odd parity is enough. All three actual bits are needed by a decision tree restricted to querying individual physical bits in the worst case, because leaving any one unread can change the parity and hence the node. This is a true center repair, not a one-bit encoding of all eight physical orientations. The census also detects ambiguity between different isomorphism types of equal Hamilton count elsewhere, so it did not merely use the path-count histogram.

The 998001 cut deletes the two opposite corners in whatever axes are chosen for the double 3-exponent. The minimum joint interface after the cut is 31 states, retaining eight nodes. If one insists on retaining the maximum nine nodes, the minimum is **33**: use the same pairing with the middle load unrestricted. The tenth node, transitive, is inevitably lost, since on the fixed increasing spine it occurs only when every free arc points forward, a corner the cut deletes. A marked seam sentinel restores it without altering the 21 divisor addresses. This is why the arithmetic alphabet and the tournament quotient can be synchronized only after marking what each forgot.

The executable proof enumerates all \(64\) labeled spine orientations, compares each by all relabelings and converse, then exhausts the \(15\) pairings and the three positions of the free axis. The parity rule is checked at all eight center orientations.

## 6. What transfers, and what does not

Here the import works because there are specific maps: guarded code to legal cylinders, central insertion to an affine Fibonacci transport and phase update, and quotient plus a sidecar to an actual tournament node. These maps preserve forward, reverse, and weighted operations in the stated senses. Losing just a direction or a guard demonstrably changes the result. This is a small model for what an arithmetic transfer theorem would have to supply, not an assertion of a global shtuka over \(\operatorname{Spec}\mathbb Z\).

The function-field comparison remains useful when the regime is stated. For example, [Bary-Soroker's prime-tuple theorem](https://doi.org/10.1093/imrn%2Frns249) is over large finite fields; that is not the integer Hardy–Littlewood conjecture. [Fargues–Scholze](https://arxiv.org/abs/2102.13459) geometrizes the **local** Langlands correspondence, with local shtuka applications; it does not establish the global transfer assumed in the premise. [Tao's Collatz theorem](https://arxiv.org/abs/1909.03562) is about almost-all attainment of almost bounded values, not all seeds reaching the guarded or compensated language. The long analogy list does not identify one theorem, one field-size regime, or one method that transfers every item.

Replay: node replay.cjs.
