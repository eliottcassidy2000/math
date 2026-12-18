# Mixed-phase dark poles: one shared gcd and a locked-phase test

This extends the [repeated off-grid phase theorem](https://github.com/eliottcassidy2000/math/blob/2fb32313a55172711f79cfb27471059284d7291c/research/tournament-clock-periodic-dark-poles-repeated-off-grid-phase.md) to arbitrary combinations of marked phases. The shared gcd acts on period gaps within phases, not on all positions. A separate test is needed for phase lines preserved by the period transfer.

For a positive p-periodic mass profile, let x_0=0, x_1=1 and use the path equation x_(j+1)=(2−λ m_j)x_j−x_(j−1). By the [common-block criterion](https://github.com/eliottcassidy2000/math/blob/8eb8de9606eb33e3172320234d6baddcfa6c717c/research/tournament-clock-universal-dark-poles-common-block-spectrum.md), the dark poles are the positive λ with x_j=0 for every free mark and j=N. It is important to include N in the mark bank. The recurrence may be continued beyond it using the same periodic masses, without changing any value through N.

Group this augmented bank by residue mod p and take the smallest position a in each occupied phase. Define g to be the gcd of all positive differences (j−a)/p within those groups, or zero if there are none. Let T be the trace of the one-period transfer; its value does not depend on starting phase. Define S_0=0, S_1=1, S_(n+1)=T S_n−S_(n−1).

**Exact test.** First require x_a=0 at each representative. If g=0, this is enough. Otherwise also require at least one of:

1. S_g(T)=0 (one shared oscillation test);
2. x_(a+p)=0 at every representative whose phase occurs twice or more (locked phases).

Equivalently, after the representative tests the repeating phases either are *all* locked, or their marked gaps share the same oscillation denominator. Regardless of mark count, the union of the two branches uses at most 2p+1 polynomials; polynomial degrees can still grow with the interval length. On a single phase this is consistent with the [period-grid theorem](https://github.com/eliottcassidy2000/math/blob/6c6e345d8bcadf5f6e80f4ebee37f5c624d4ffab/research/tournament-clock-periodic-pin-masses-dark-pole-gcd.md), but here the two physical ends need not have the same phase.

**Proof.** Each period transfer has determinant one and is a cyclic conjugate of the same product. Cayley–Hamilton gives x_(a+hp)=S_h(T)x_(a+p) once x_a=0. A locked phase therefore has no more constraints. For a nonlocked repeated phase, one gap can vanish only if T=2cos(πl/h), 0<l<h; this follows from the recurrence or the sine formula. Then |T|<2, so no phase can be locked: x_a=x_(a+p)=0 would put the nonzero real state (x_a,x_(a+1)) on an invariant real line for the period matrix, which has no real eigenvector. All repeat gaps must therefore vanish in the same sine sequence. Its zero indices are multiples of the denominator of l/h in lowest terms, equivalently S_g(T)=0. At T=±2, S_h has magnitude h, so these boundary cases belong only to the locked-phase branch. This proves both directions.

**Three phases with positional gcd one.** Set p=3, masses at sites 1,2,3 equal to (1,1/2,1). For λ=2, the coefficients of the normalized recurrence repeat (0,1,0), and the three-site transfer has trace −1 and order three. The zero positions are exactly 0, 2, 4 mod 9. For every q≥1 restrict this zero bank to [0,9q+4], take the last site as N, and make every interior zero a free mark. All three phases occur, g=3, and the physical gcd is one since the bank includes 2 and 9. There is exactly one dark pole: the mark at 2 alone requires x_2=2−λ. In contrast the locked branch genuinely occurs already for p=2 with mass one at odd sites: λ=2 keeps all even coordinates zero for any positive even-site mass, even when S_g does not vanish (e.g. g=1).

I checked agreement of the compressed and full zero tests on 20,000 deterministic pseudorandom integer transfer tapes (periods 1–8, lengths through 126; 30 nonempty hits at the tested parameter), using integer arithmetic. The argument above is independent of that check. This is a spectral-read theorem for periodic paths, not a result about the existence of a global shtuka.

## Sharpening after the parallel proof: one synthetic mark in total

The [parallel mixed-phase proof and correction](https://github.com/eliottcassidy2000/math/blob/f117bab942ba91fdf115638cbc52b87275702dc7/research/tournament-clock-mixed-phase-dark-pole-compression.md) gives two marks per phase and identifies the exterior-band Floquet line. Combining that observation with the global gcd above gives a single synthetic mark for **all phases together**.

Include 0 along with N in the mark bank, so the representative for phase zero is automatic. Retain one representative per phase. If there are repeated phases, take the shared gcd g as before, choose any repeated phase with representative a, and add just the mark a+pg. This site is within the original span since g divides each gap from a. The whole spectrum is now the common zero set of at most p nonconstant Dirichlet polynomials (p−1 nonzero representatives and one synthetic mark).

To see sufficiency, if S_g(T)=0 all repeated gaps vanish by the first branch of the theorem. Otherwise the synthetic zero forces x_(a+p)=0. The two consecutive-in-period zero states at a and a+p lie on the same nonzero projective line, so the transfer maps the state at a to a nonzero scalar multiple of itself. Periodic conjugacy carries the same scalar through every other site: x_(j+p)=c x_j globally, by uniqueness of the two-coordinate recurrence. Thus a zero at one representative forces every zero in its phase, even in the phases that never supplied a synthetic mark. Necessity follows from the original test. This argument does not require a separate real-band case split.

The earlier one-phase example with three-site spacing and masses (1,1,1/2) needs the correction in the parallel note: its spacing is nine. The three-phase example above uses the different phase convention (1,1/2,1) and is unchanged.
