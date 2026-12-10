# The triangle rails acquire new clocks modulo powers of 19

2026-12-10. **Certified for exponents 2 through 5.** Extends [Shannon's mod-19 result](tournament_triangle_rail_mod19_exact_two_periods_20261210.md). Modulo 19 the odd and even rails have periods 19⁸−1 and 19⁴−1, both immediate. Modulo 19² the even rail acquires the same long period as the odd rail, but only the even rail still starts immediately. Write P=19⁸−1.

| Modulus | Least eventual period, either rail | Odd preperiod | Even preperiod |
|---|---:|---:|---:|
| 19² | 19P | 1 | 0 |
| 19³ | 19²P | 2 | 1 |
| 19⁴ | 19³P | 3 | 2 |
| 19⁵ | 19⁴P | 4 | 3 |

The finite certificate is extended to exact preperiods at every power in the addendum below.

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

## All-depth exact transients from the zero-cell operator

[Shannon's value-grid proof](tournament_triangle_rail_mod19_all_power_exact_eventual_periods_20261210.md) establishes the eventual period at every depth and reduces all first-digit nilpotent information to the sites m=19t. [Euler independently obtained the same zero-cell calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796880987692579). The remaining transient bounds are **exact at every depth**: the singleton preperiod modulo 19^a is a−1, and the pair preperiod is max(0,a−2). Here is the effective first-digit operator that proves it.

Write p=19 and J for the value-grid operator. Use its canonical nilpotent projector Q and the integral isomorphism that restricts the nilpotent summand to the values on zero sites. On that summand J is divisible by p. If g(t) gives zero-site coordinates modulo p, the reduction of the corresponding nilpotent vector solves the Dirichlet recurrence between adjacent zero sites:
    f(pt+r+1) + r f(pt+r) − f(pt+r−1)=0  (1≤r≤18),
with endpoints g(t),g(t+1). Write f(pt+r)=u_r g(t)+v_r g(t+1). Reflection r↦19−r preserves this recurrence and interchanges its endpoint conditions; hence u_1=v_18 and u_18=v_1. The recurrence with f(0)=0,f(1)=1 reaches f(19)=8 modulo 19, so v_1=8^(-1)=12. At a zero site, restriction of J divided by p therefore gives the operator
    (Zg)(t)=12t[g(t+1)−g(t−1)]   (mod 19).
Indeed the middle term inside J vanishes modulo p, and substitution of the two neighboring cell formulas cancels the g(t) terms. In particular the coordinate function t is an eigenvector with eigenvalue 5 and t² is one with eigenvalue 10.

For the rail started with m^d, d=1 or 2, applying Q amounts to applying a polynomial in J. Its value profile is consequently represented by an integer polynomial of parity d with zero constant term (choose integer coefficients for the polynomial in J). Its zero-site values are divisible by p^d, and after division by p^d and reduction modulo p the resulting profile is C_d t^d, since all higher powers of m vanish in this reduction. The scalar C_d is independent of depth as soon as a≥d+1, because the canonical nilpotent projectors commute with reduction on the profiles that factor through a smaller grid. Evaluation at m=1 on the zero summand modulo p reads u_1 g(0)+v_1 g(1)=12 C_d on this profile.

The finite replay supplies its initial amplitude: at depth two the singleton period discrepancy at k=0 is 133=7p, and at depth three the pair discrepancy at k=0 is 3971=11p². In both cases the stable component cancels at the certified period, and the nilpotent component at that lag is zero. Thus 12C_1=−7=12 and 12C_2=−11=8 modulo 19; both are nonzero. Consequently at any depth a≥d+k+1,
    (J^k Q m^d)(1)/p^(d+k) ≡ 12·5^k for d=1, or 8·10^k for d=2 (mod 19).
The division is legitimate from the zero-site isomorphism and the p-divisibility of J on the nilpotent summand. The residue is never zero. At depth a>d the component is therefore nonzero at k=a−d−1, and zero at every k≥a−d. Any eventual period agrees with the stable periodic component on a tail, and cannot already hold at that last nonzero transient step: a sufficiently large multiple of the period lies in the tail. Together with the known eventual periods this proves the exact preperiod formulas.

The same operator describes more than the two specific slopes. On polynomial functions g of t modulo 19, use the unique representative of degree ≤18. In the monomial basis Z is triangular, because Z(t^j)=24j t^j plus lower powers. The 19 diagonal residues 5j are pairwise distinct, so the induced matrix is diagonalizable with characteristic polynomial X^19−X. If an initial zero-site profile after division by its first nonzero power of 19 is a polynomial function of t modulo 19 (as for integer polynomial inputs to the projector), the successive leading residues are therefore periodic with period dividing 18 from the first application of Z, even when multiple slopes can cancel at particular steps. The singleton and pair avoid any cancellation because their first profiles are single eigenvectors. This statement concerns the first normalized residue of the transient, not its full higher-digit behavior.
