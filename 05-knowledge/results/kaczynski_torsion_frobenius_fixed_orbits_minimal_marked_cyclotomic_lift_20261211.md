# The least integral mark that recovers Frobenius-collapsed torsion directions

2026-12-11. Extends [Hadamard's scalar fixed-orbit obstruction](hadamard_torsion_all_moduli_progression_double_clock_20261211.md) and the [p-option perspective metric](kaczynski_tournament_palette_perspective_up_down_integral_metric_20261211.md). This is a discrete test of what it means to retain one marked integral lift, not a construction of an absolute shtuka or analytic descent.

Let A have finite odd order on the marked torsion group. On an A-orbit of length m, a scalar descended chart sees only the orbit. If 2v=A^j v, it cannot see this progression (regardless how many charts are used). But a finite-rank integral *equivariant mark* can retain the in-orbit translation j, simultaneously over Q and modulo every prime. If the orbit lengths to be retained are the set S, the exact minimum rank is
```
sum_(distinct prime powers q^a occurring as q^v_q(m)>1 for some m in S) φ(q^a).
```
Here on each length-m orbit the mark is required to have exact period m under the same integral finite-order operator; a period-one mark may be zero. If a nonzero mark on fixed orbits is separately required, add one trivial summand. This is not a minimum over scalar charts; those cannot encode a nontrivial odd cycle in binary signs.

## Lower bound and a uniform integral construction

Over Q, a finite-order operator is semisimple with cyclotomic blocks. The period of a vector is the lcm of the orders of its nonzero components. To realize a period m with v_q(m)=a, some block of order dividing m must have q-part exactly q^a. Thus each distinct required prime power must be supplied by some block. A block of odd order n costs dimension φ(n)=product φ(q^a) over its prime-power parts; this is at least the sum of these costs when there are at least two factors (each is at least 2). If the lattice operator has even order, only its odd cyclotomic factors can contribute to an odd-period mark, so the same lower bound holds. Summing block costs proves the claimed rank lower bound.

For every required prime power q^a use the lattice Z[X]/Φ_(q^a)(X), with operator multiplication by X. For period m take 1 in the matching prime-power block for every prime dividing m, and zero in the others. This mark has exact period m integrally. It retains its period **at every coefficient prime**:
* In characteristic not q, the roots of Φ_(q^a) remain primitive q^a-th roots by separability of X^(q^a)−1 and the cyclotomic quotient.
* In characteristic q, the polynomial reduces to (X−1)^((q−1)q^(a−1)). If q^a does not divide j, the multiplicity of one in X^j−1 is at most q^(a−1), strictly smaller than (q−1)q^(a−1) because q is odd. Therefore X^j·1 differs from 1 even in that reduction.

The last point is the crucial integral lift: replacing the ramified block by its sole scalar eigenvalue modulo q would lose the whole q-part, while the unsplit operator and the same marked vector retain it. Antipodal signs can be kept as a separate tag (especially in characteristic two); the assertion here concerns the odd Frobenius period.

With one chosen representative per orbit, assign A^j v the marked vector U^j w_m. Whenever the doubling direction lands on the same orbit, record its actual comparison through this mark, rather than equality of the two orbit labels. Since 2v=v forces v=0, a nonzero collapsed doubling orbit has nonzero shift and is now detected in every reduction. For a ratio r with r v=v literally, such as 4 on nonzero 3-torsion, no mark can distinguish the identical elements. This separates true point equality from a quotient collision.

## The real norm and the single scalar chart obstruction

Give each cyclotomic block the Euclidean norm of all its complex embeddings. The common mark has squared norm equal to the rank of its selected blocks; no local choices are needed to rebuild it. The squared distance in one block is 2[φ(q^a)−c_(q^a)(j)], where c is the Ramanujan sum of the q^a primitive roots to the jth power. This follows by summing the squared chord lengths of the marked embeddings. In particular the same marked lift has a precise real read and integral mod-prime visibility, not only a spectral sector at a chosen prime.

For comparison, asking for one scalar skew chart to see every ratio-2 direction has a different exact answer: this is possible after odd-order descent iff ord_l(2) has two-adic valuation exactly one for every prime l dividing the torsion exponent. To see invariance under descent, on the doubling orbit of an element of order n, the rotations identified by A form a subgroup of the original cycle of odd order. Hence its quotient length has the same two-part. Also being self-negative in the quotient is equivalent to being self-negative before quotient: if 2^j v=−A^i v, raise the relation to the odd order of A to recover a power of doubling taking v to −v. On l-torsion an odd doubling length gives the paired odd-cycle obstruction, while a length divisible by four gives a self-negative even half. This proves necessity prime by prime. Conversely ord_(l^e)(2) has the same two-part as ord_l(2), since the unit kernel of reduction has odd order. If all those two-parts are exactly two, the half-order congruences for −1 are compatible by CRT on every divisor of the torsion exponent: each half-order is an odd multiple of the odd part of the relevant l-order, and the 2-parts are all the same. Thus every doubling cycle is self-negative with odd half and one alternating chart works. This criterion is unaffected by enlarging the base after odd descent; by contrast the integral mark above addresses quotient blindness directly.

## Exact repeated-prime comparison defect

On one block of order q^a, suppose b=v_q(j)<a. The shift difference U^j−I has cokernel
```
coker(U^j−I) ≅ (Z/q Z)^(q^b)
```
and no defect at other primes. Indeed its determinant in absolute value is |Norm(1−ζ^j)|=q^(q^b): 1−ζ^j has primitive order q^(a−b), the corresponding norm is Φ_(q^(a−b))(1)=q, and the embeddings repeat q^b times. Independently the mod-q computation above gives exact corank q^b, since the power (X−1)^(q^b) is exactly the initial factor of X^j−1 in that block. Thus each of the q^b nonunit Smith factors must equal q. If q^a divides j the entire block is fixed instead. This is a precise separation between nonzero marked response and failure of surjectivity: the mark still detects the shift in the most singular residue chart while the comparison matrix has q^b missing directions. On a direct sum the factors add over the active blocks, providing a read of translation depth rather than just of where a shift occurred.
