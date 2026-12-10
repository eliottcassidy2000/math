# The triangle rails acquire new clocks modulo powers of 19

2026-12-10. **Certified for exponents 2 through 5.** Extends [Shannon's mod-19 result](tournament_triangle_rail_mod19_exact_two_periods_20261210.md). Modulo 19 the odd and even rails have periods 19⁸−1 and 19⁴−1, both immediate. Modulo 19² the even rail acquires the same long period as the odd rail, but only the even rail still starts immediately. Write P=19⁸−1.

| Modulus | Least eventual period, either rail | Odd preperiod | Even preperiod |
|---|---:|---:|---:|
| 19² | 19P | 1 | 0 |
| 19³ | 19²P | 2 | 1 |
| 19⁴ | 19³P | 3 | 2 |
| 19⁵ | 19⁴P | 4 | 3 |

No pattern for all powers is asserted by this finite certificate.

## A small matrix rather than a periodic orbit search

Use the [two central-factorial bases](tournament_path_cover_tomography_by_repeated_strong_triangle_closure_20261210.md), with p_j(m)=m∏_(i=1)^j(m²−i²) and q_j(m)=mp_j(m). Since p_j is the product of 2j+1 consecutive integers at every integer m, it vanishes identically modulo 19^a once 2j+1≥19a. The same holds for q_j. Thus a tridiagonal matrix of size n=ceil((19a−1)/2) suffices over Z/(19^a) in either parity. Its column j has rising coefficient 1 at row j+1, diagonal a_j=j²+6j+3 (odd) or j²+6j+5 (even), and downward b_j=2j²(2j+1) (odd) or 2j(j+1)(2j+1) (even) at row j−1; truncate terms outside the matrix. Let v be the vector with coordinate zero equal to 1 and all others zero. The Hamiltonian count is coordinate zero of M^k v.

For a proposed period T let w=M^T v−v and read w, Mw, M²w, … at coordinate zero. If n consecutive readings vanish from step s, Cayley–Hamilton over Z/(19^a) guarantees all later ones vanish. Thus the preperiod and period tests require only binary matrix powering and n consecutive reads. To test minimality, try T divided by each prime factor: any least eventual period of a sequence with eventual period T divides T.

## Replay data

For T=19^(a−1)P, the initial nonzero-length prefix through the last nonzero reading is as follows; each indicated prefix is followed by at least n consecutive zeros.

| a | Odd prefix | Even prefix |
|---|---|---|
| 2 | 133 | empty |
| 3 | 3021, 5776 | 3971 |
| 4 | 112765, 88084, 27436 | 79420, 102885 |
| 5 | 1285654, 479047, 1070004, 130321 | 731025, 1015132, 2215457 |

For a=2, T has prime factors 2,3,5,17,19,181,3833. The readings at k=1 for T divided by these primes are respectively 357,322,29,359,209,244,101 in the odd rail, and 95,140,80,38,190,232,0 in the even rail. The last even candidate instead has reading 38 at k=2. All are at or after the verified preperiod, so none is an eventual period. For a=3 through 5 the result at a=2 already excludes removing a factor of any prime other than 19. For T/19, nonzero witness indices for a=3,4,5 respectively are 3,4,5 in the odd rail and 4,4,5 in the even rail.

Pseudocode for reproducing all residues using exact integers:
    w = (binary_power(M,T,19^a)*v - v) mod 19^a
    for k in range(n+5):
        print(w[0])
        w = (M*w) mod 19^a

These clocks differ from a straightforward lift of the two mod-19 periods: a sector invisible to the even rail modulo 19 becomes visible modulo 19², and the odd rail acquires a genuine initial transient.
