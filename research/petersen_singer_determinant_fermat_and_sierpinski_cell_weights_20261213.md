# Which Petersen edges survive a Singer step, and how 78,557 colors Rule 90

The [fixed-fringe atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md) distinguishes the physical pentagon lift (5+10) from an imposed cyclic lift (15), with the five vertical triangles in both pictures. Read its [physical transport proof](https://github.com/eliottcassidy2000/math/blob/d12080e157ce58a74a3521579ff6958fd99ec9d9/research/ramanujan_odd_pole_dyadic_fringe_petersen_ternary_transport_20261213.md), the [determinant chart](https://github.com/eliottcassidy2000/math/blob/c0ba62490742b48a665217b8a39834ff1373f73e/research/ramanujan_petersen_determinant_covers_and_book_saturated_fibers_20261213.md), and the [marked Ogg/Mazur comparisons](https://github.com/eliottcassidy2000/abstract-structures/blob/9ff647183b464e682b249027434a0c1dc8ff097c/abstract-concepts/first25-ogg-mazur-petersen-marked-operators.md). The [period-36 classification](https://github.com/eliottcassidy2000/each-problem/blob/main/sierpinski-78557/full-period-36-cover-classification.md) supplies the actual Selfridge classes; its finite minimization is not an unrestricted one.

## 1. A Singer cycle keeps exactly one physical edge per seam

Let q be an even prime power and identify F_(q²) as a two-dimensional F_q space with a fixed nonzero alternating determinant. For a generator α of F_(q²)^*, multiplication by α is a Singer cycle of length q²−1. On the q+1 projective lines it is a (q+1)-cycle. Its (q+1)-st power is multiplication by the primitive scalar N(α)=α^(q+1), so the step-(q+1) subcycles are exactly the q+1 fiber cycles of length q−1. This provides a literal field model for the fifteen Petersen marks and the five triples when q=4. Compare the independent [fifteen-edge census and Hamilton control](https://github.com/eliottcassidy2000/abstract-structures/commit/0f2a77a942b64e6cc2a34c7e598ae94cff7fb9b9) and [shifted Rule-90 finite-ring realization](https://github.com/eliottcassidy2000/abstract-structures/commit/08ba2941a5f2facc80bd9eb15a65f449433776c6). The field-tower statement below is not a claim that the same cellular rule stays primitive at wider widths.

For edge v→αv put d(v)=det(v,αv). It is nonzero because α is not in F_q, and
$$
 d(αv)=N(α)d(v),\qquad d(sv)=s^2 d(v)\quad(s\in\mathbb F_q^*).
$$
The norm formula is the determinant of the multiplication map (its eigenvalues are α and α^q after extending scalars). Squaring permutes F_q^*, so across the edges from one fixed fiber to the next **exactly one is in each nonzero determinant class**. In particular exactly q+1 of the q²−1 Singer edges have determinant 1. When q=4 this is exactly **5 out of 15**, not 13 out of 15 as in the parity repair obtained by one local destination swap. The two readings differ because the Singer lift is scalar-linear on *every* seam, whereas the physical matching is scalar inversion (up to a factor). In fact the same one-edge coincidence holds for any map s↦cs compared with s↦d/s on a seam: cs²=d has a unique solution. An arbitrary physical Hamilton circuit may use other projected walks; no bound on such circuits follows.

At q=2^(2^m), the number of fibers is the Fermat number F_m and the number of scalar sites per fiber is q−1=F_0···F_(m−1). The maps remain exact when F_m is composite. In particular **F_5 = 641·6,700,417**: the same construction has that many fibers, rather than failing at level five. The earlier scope restriction matters: this clock does not derive the five Platonic solids (their incidence/curvature is separate), certify primality at any new level, prove there are no further Fermat primes, or make Ogg and Mazur's arithmetic labels equivariant. The marked 5-torsion involution-pair map lives on the same sites; the arithmetic partitions have block sizes 6,5,4 and 5,6,4, not five blocks of size three, so cannot be invariant for the scalar triangle rotation.

## 2. The exact seven-color counting law on the Sierpiński triangle

In the single-seed Rule 90 cone, identify a cell in row n with j where its horizontal coordinate is 2j−n. Over F₂ its bit is binomial(n,j) mod 2. Factoring (1+X)^n as a product of (1+X^(2^i)) over the 1-bits of n shows that an occupied cell is exactly a pair of binary addresses (n,j) with j a submask of n. Per digit the three choices are (0,0),(1,0),(1,1), so the first 2^d rows contain 3^d occupied cells.

The [independent seven-prime address census](https://github.com/eliottcassidy2000/math/commit/30fbd7d1a59a99c29a047ff63df071bff0a5231f) counts cover addresses and CRT lifts. The following instead weights occupied automaton cells, even within one exponent class. Color each occupied cell by the **first** prime in order 3,5,7,13,19,37,73 whose Selfridge class covers its row n. Respectively the classes are n≡0 mod 2, 1 mod 4, 1 mod 3, 11 mod 12, 15 mod 18, 27 mod 36, 3 mod 9. For n≥1 these primes are proper divisors of 78557·2^n+1; row zero is assigned according to its congruence. The coloring uses the row address as side information, not the visible binary bit alone.

At depths d=2+6h put A=729^h, B=27^h, C=57^h. The counts in the above prime order are
```
3A, 2A, 4(A−B)/3, 4(A−B)/3,
4(A+2B−3C)/9, 4(A+2B−3C)/9, 4(A+2B+6C)/9.
```
Their sum is 9A. The limiting fractions are (1/3, 2/9, 4/27, 4/27, 4/81, 4/81, 4/81), unlike uniform exponent counting mod 36. The 73 color initially has an excess; its excess over the 19 or 37 color is exactly **4·57^h** cells. In proportions the ninth-root error is controlled by C/A=(19/243)^h.

**Proof of the counts.** The low two row bits have weights 1,2,2,4. The even residues go to 3 and residue 1 mod 4 to 5, leaving residue 3 mod 4 with weight 4. Each block of six high bits contributes, at a ninth root of unity ζ, the product of (1+2ζ^u) over u in (Z/9)^*. This is 729 for ζ=1, 27 for primitive cube roots (each of the two nonzero exponents repeated three times), and 57 for primitive ninth roots, by evaluating Φ₉(X)=X⁶+X³+1 at −1/2 and multiplying by 64. These values are unaffected by the initial factor 4 of the high bits. For high contribution r mod 9 the inverse transform therefore gives
$$
 M(r)=( A+(3[3\mid r]-1)B+(9[9\mid r]-3[3\mid r])C )/9.
$$
On the remaining rows put r=n−3. The next two primes consume the row classes 1 and 2 mod 3, with three residues each. The remaining classes n≡6,0,3 mod 9 go to 19,37,73 respectively. This proves the formula. As an independent check, start a length-36 vector with weight one at residue zero; for each bit i update w(r) to w(r)+2w(r−2^i). Grouping by first matching class agrees at d=2,8,…,38. For example at d=8 the histogram is (2187,1458,936,936,272,272,500).

No prime term for a smaller coefficient follows: this calculation colors occupied cells by a *known* divisibility cover, not by a new primality rule. Nor does the ternary number of occupied addresses transfer to the ternary inverse Collatz tree: a submask digit is independent of other digits, whereas signed Collatz inverse branches have arithmetic eligibility and carry conditions. A Pollock transfer would still need to preserve positive figurate terms and integrality; no such map is supplied here. The honest common move is retaining the mark (a projective line or an exponent residue), then checking a new operation on it instead of identifying coincident cardinalities.

### OR versus XOR on the same cells

[The independent ring test](https://github.com/eliottcassidy2000/math/commit/379481238f6570bcc3e13961725a77e6cf0f42d4) observes that XOR loses 13 of the 36 exponent residues. Those are 1,4,10,12,13,16,21,22,25,28,30,33,34. To count the loss in the *infinite-cone cells*, multiply M(n−(n mod 4)) by the low-bit weight 1,2,2,4 and sum those thirteen residues. The coefficients of A,B,C in the numerator are 22,−1,−3. Thus XOR loses exactly (22A−B−3C)/9 cells, a limiting **22/81**, not the row proportion 13/36. This is a different clock statistic from the temporal period of a finite Rule-90 ring.

### The cone supplies the even ternary guard rail

The ninth-root number 57 is not just a numerical echo. At any scale consider a primitive 3^j-th root ζ and one block of 2e binary row digits, e=3^(j−1). Powers of 2 run through the units mod 3^j (since 2 has order 2·3^(j−1), by lifting 2²−1=3). The unnormalized Fourier multiplier of the Rule 90 cell weights is therefore
```
P_j = product over all units u mod 3^j of (1+2ζ^u)
    = 2^(2e)−2^e+1 = (2^(3e)+1)/(2^e+1).
```
This evaluates the cyclotomic polynomial at −2; using reciprocal roots gives the same product. The factor 3 has valuation exactly one, either by LTE or by substituting x=−1+3t in x²−x+1. Every other prime ℓ dividing P_j has ord_ℓ(2)=2·3^j: it gives 2^(3e)=−1 and cannot have order dividing 2e, since x=±1 would yield 1 or 3. The eigenvalues P_1=3 and P_2=57 show the initial exception and then the guard 19 with order 18, precisely the 19 used in Selfridge's cover. For every j≥2, P_j>3 so an even-rail prime exists. Compare the [separate finite-ring odd-rail clock](https://github.com/eliottcassidy2000/math/commit/1e312ce2803683fc6e747a373c40ea39a51fe55a) and the [construction requiring both rails](https://github.com/eliottcassidy2000/abstract-structures/commit/439720de81e46fda097fc8d5aa12c82dda48ee90). The multiplier supplies allowed periods, not the residues or the size of an admissible Sierpiński coefficient.
