# Allowing the coefficient characteristic to divide the group order

This extends the [sharp good-characteristic field bank](euclid-abelian-tensor-universal-good-field-bank.md) and [Lagrange's noisy version](lagrange-abelian-tensor-feedback-field-budget-with-lies.md). Fix N. Read the exact local equivalence class of the full addition tensor over a finite coefficient field. The field characteristic may now divide N. For a nonadaptive bank with at most t false whole reports and s announced erasures put d=2t+s+1.

* If N is squarefree, the budget is zero.
* Otherwise the fixed budget is d, **except** when 16|N and some odd p with p²|N satisfies 2^(p−1)≡1 mod p².
* In that exceptional case the exact fixed budget is ceil(3d/2).

In particular, without noise the only obstruction to one field is the conjunction of the dyadic cutoff with an odd base-2 Wieferich obstruction in the order. For instance N=16·1093² qualifies: direct repeated squaring gives 2^1092≡1 mod 1093². This says nothing about the distribution of such primes. The adaptive noisy optimum in this extended model is not asserted.

## Available rows

Use [Heraclitus's mixed-characteristic classification](heraclitus-abelian-point-group-tensors-exact-finite-field-masking.md): the characteristic-primary group is read in full; other primes give the rows v_p(q^k−1). If 16∤N the earlier universal good field already works. If 16|N then no odd characteristic reads both dyadic rows 1 and 2. In characteristic two, q=2^f reads the entire dyadic law. For each odd p, the first positive row seen is v_p(2^(p−1)−1)+v_p(f); this follows by the odd-prime lifting-the-exponent formula, since ord_p(2) divides p−1, changing the exponent f only by a divisor prime to p to make it a multiple of that order. Therefore one can choose infinitely many distinct characteristic-two fields simultaneously reading all odd rows at nonobstructed primes, by taking f coprime to all odd p|N. An obstructed prime p never has its row one read in characteristic two. If no odd prime with p²|N is obstructed, these are universal fields and d copies tolerate the noise. The two-law Hamming lower bound gives d whenever there is more than one possible law.

## Three query types, and an exact three-direction lower bound

For the exceptional case fix an obstructed p. Choose a central law whose dyadic exponents begin with (2,2) and whose p-exponents begin with (2); fill remaining primary exponents with ones. Compare it to three neighbors, separately changing the dyadic exponents to (2,1,1), to (3,1), and the p-exponents to (1,1). Their changed rows are respectively just dyadic 1, dyadic 2, and odd-p 1. Every coefficient field distinguishes at most two neighbors from the central law: odd fields miss one of the first two, and characteristic two misses the third. The minimum distance from the central law to each neighbor must be at least d. Otherwise a single erased/false-report transcript is consistent with both. Thus 2·(number of fields)≥3d.

For sufficiency take three types, with independently chosen distinct fields:
* Type A: good prime q≡3 mod 8, meeting all odd requirements by CRT. It reads dyadic row 1 and every row ≥3.
* Type B: good prime q≡5 mod 8, meeting all odd requirements. It reads every dyadic row ≥2.
* Type C: characteristic two and extension degree coprime to all odd primes dividing N. It reads the entire dyadic law, and at least the required rows at nonobstructed odd primes.

Every necessary torsion row from the [row-panel criterion](euclid-abelian-tensor-universal-good-field-bank.md) is read by at least two of the three types. If d=2e, take e of each type. If d=2e+1, take e+1, e+1, e, respectively. Every differing law pair now differs in at least d report slots, which suffices to decode exactly with the stated errors and erasures. The CRT choices have infinitely many prime representatives by Dirichlet; the type-C extensions also allow distinct choices. The exact saving over the good-characteristic fixed budget 2d comes from the three overlapping covers, not a change in the information within any single report.
