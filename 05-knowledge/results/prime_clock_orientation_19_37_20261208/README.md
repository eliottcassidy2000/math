# Prime clocks 19 and 37: a shared ternary sector, different orientation bits

Follow-up to [prime rays and the reciprocal simplex budget](../chanpak_prime_geometry_harmonic_19_37_20261208/README.md), [dyadic rank splits](../dyadic_simplex_rank_splits_20261207/README.md), and [Collatz and the golden clock](../golden_collatz_square_sum_harmonics_20261208/README.md). There are three quantities to distinguish: simplex rank, multiplicative clock period, and the minimum register that survives arc reversal.

## Two ways to read the same primes

19−1=6·3=2·9, whereas 37−1=6·6=4·9. Both fields have a sixfold Eisenstein unit action: their norms are N(5+2ω)=19, N(7+3ω)=37 for ω²+ω+1=0. Concretely ω maps to 7 modulo 19 and 10 modulo 37, and the six units act freely on nonzero directions. Thus there are three hexagonal direction orbits at 19, six at 37. This is a quotient of the triangular lattice, not a finite Euclidean unit-distance embedding.

The reciprocal simplex budget (2,3,6) is exactly 1; (2,4,8) uses 7/8. In the clock, the first triple gives actual cyclic quotients at both primes, with the size-six quotient combining mod 2 and mod 3. The second is a chain of nested binary readings: 19 permits mod 2 only, 37 permits mod 2 and mod 4, and neither permits mod 8. These quotient facts are logically separate from the exponent budgets.

## The exact orientation lift

2 generates both multiplicative groups (the replay lists all powers). Write a nonzero displacement as 2^t. A translation-invariant tournament is a choice of sign s(t) with s(t+(p−1)/2)=−s(t). Such a sign can factor through t mod m, m dividing p−1, iff (p−1)/2 is nonzero in the quotient: if nonzero, its translation is a fixed-point-free involution, and one assigns opposite signs in each pair. In particular for p−1=2^a h with h odd the least possible m is 2^a. This proves a general minimal dyadic register law for cyclic prime clocks.

- At 19, + for even t is the Paley tournament. Negation advances t by 9, switching parity.
- At 37, negation advances t by 18, preserving parity. Neither the common mod-6 register nor even the whole reduction C36→C18 can orient its arcs: they identify every displacement with its negative. Keep t mod 4 and orient positively at 0,1 and negatively at 2,3. All four choices that are invariant under the order-nine odd subgroup differ by an exponent shift, hence give isomorphic tournaments by field dilation. This is a quartic construction, not the undirected quadratic-residue Paley graph.
- The smaller 19-address paired with one deck bit is sufficient at 37: represent t=t₀+18b, 0≤t₀<18. Then the sign is (−1)^b times the sign at t₀. One bit is also necessary, even if the entire 18-address is known.

This does not assert an additive transport F₃₇→F₁₉. It compares the cyclic displacement coordinates. On the full common 36-clock, the lifted mod-19 tournament sign uses Fourier frequency 18, while mod-37 quartic signs use 9 and 27. At the coarse mod-18 quotient the latter cancel exactly.

## A joint clock where 2 and 3 really are independent controls

Write (u,v)=(log₂ x mod 18, log₂ y mod 36), for (x,y) a nonzero residue in both fields. Multiplying by 2 adds (1,1), while multiplication by 3 adds (13,26), since 2¹³≡3 mod 19 and 2²⁶≡3 mod 37. Consequently (a,b)↦2^a·3^b, with 0≤a<36 and 0≤b<18, is a bijective address system for all 648 pairs: set b≡7(v−u) mod 18, then a≡v−26b mod 36. This is a literal way to select the two modular addresses without aliasing. Restricting to powers of 2 leaves only 36 pairs, the diagonal projection, so treating the two prime sieves on a single binary ray as independent loses a factor of 18 in address space.

For orientations alone, 4 switches the 37 sign and preserves the 19 sign; 12 switches the 19 sign and preserves the 37 sign. For exact pointwise control, 2¹⁸ acts as (+1,−1) on the two fields, and 2¹⁸·3⁹ acts as (−1,+1). This is the promised odd-clock/no-loss control at finite moduli, not an absolute-height tournament selector.

## The added bit changes the second moment

Let D be the selected positive differences and S the skew sign matrix, S(x,y)=sign(y−x) with zero diagonal. Put λ(a)=|D∩(D+a)|. The same-direction agreements are 2λ, so the row inner product at displacement a≠0 is 4λ(a)−p+2. At 19, λ=4 in both classes. At 37 it is 7 on squares and 10 on nonsquares. To check the latter only displacements 1 and 2 need be tested: D is invariant under 2⁴ and λ(a)=λ(−a), and the positive set is explicitly

    {1,2,7,9,10,12,14,15,16,18,20,24,26,29,31,32,33,34}.

Thus SSᵗ=19I−J at 19, whereas SSᵗ=37I−J−6Q at 37, with Q the symmetric quadratic-character matrix. The additive quadratic Gauss sum gives Q eigenvalues ±√37 on the centered space (each 18 times): the two spectral values are 37±6√37. In particular 37=6²+1 makes the weaker value √37/(√37+6), not zero. Each arc belongs to 5 directed triangles at 19; at 37 the two outgoing classes give 11 and 8, respectively, whose sum is 19. The uniform Paley second moment is not preserved by the extra orientation bit.

This gives a small exact model of what a tournament port has to preserve: an orientation register can disappear in a common quotient even when modular addresses still look aligned. Keep the deck bit, or the cross-response it controls, before asking for a physical repair. No claim about exact Hamiltonian spectrum coverage follows.
