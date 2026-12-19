# Exact positive octahedral shells for the cube, FCC, and BCC

Use the [three-pair octahedral chart](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/research/pollock-ternary-centre-three-selector-geometric-law.md) and the [cubic lattice parity rules](https://github.com/eliottcassidy2000/math/blob/eb3570f9dbe9d02037be65b64482539990cd7097/research/cubic-parity-fcc-tournament-converse-four-state-quotient.md). The lattice acts on the three **pair offsets**, not on the octahedral indices one at a time. This gives an exact interval of genuine seven-term representations and quantifies what is lost by insisting on both solids' parity tests.

Set O(j)=(2j³+j)/3, fix positive integers m,t, and write N₀=6O(m)+O(t). Then
`O(t)+Σ_(i=1)^3 [O(m+x_i)+O(m−x_i)] = N₀+4mQ,  Q=Σ x_i².`
On the interior range 0≤Q≤(m−1)², every representation of Q automatically gives *positive* octahedral indices. It is therefore a genuine positive representation, not just a congruence. The exact sets of Q in that range, depending on the lattice allowed for the offsets, are as follows.

| Allowed offsets | Exact Q condition | Density of the corresponding infinite norm set |
| --- | --- | ---: |
| Cubic: arbitrary integers | Q is not 4^a(8b+7) | 5/6 |
| FCC: even coordinate sum | Q is even and not 4^a(8b+7) | 11/24 |
| Doubled BCC: all coordinate parities equal | Q≡3 (mod 8), or 4 divides Q and Q/4 is not 4^a(8b+7) | 1/3 |
| Both FCC and doubled BCC | 4 divides Q and Q/4 is not 4^a(8b+7) | 5/24 |

Here a,b are nonnegative, and zero is allowed. The first row is the classical three-square theorem. Every representation of an even Q already has an even coordinate sum. Moreover the number of odd coordinates is exactly Q mod 4, since there are three coordinates and each odd square contributes one mod four. For Q≡3 mod 4 all three coordinates are odd, so the sharper required class is 3 mod 8; every integer in that class passes the three-square theorem and every representation is all odd. For Q≡0 mod 4 all coordinates are even and division by two gives precisely the Q/4 test. To obtain the densities sum the disjoint forbidden densities 1/(8·4^a). For the FCC row only a≥1 contributes; for BCC add 1/8 for the all-odd branch to (1/4)(5/6) for the all-even branch. An exact direct enumeration checked all 901 norms through 900.

In particular the odd BCC branch has *no further exceptions*: the progression N=N₀+12m (mod 32m), restricted to Q in the stated interval, gives actual seven-term representations with all three offsets odd. On the other hand, taking the union of FCC and BCC still misses every Q≡1 mod 4, a quarter of all shells, even though all these shells are representable in the cubic chart. No signed coordinate rotation recovers them, because all their representations have one odd coordinate rather than zero, two or three. They are recovered by adding one marked one-odd coset and its OEE rotations.

This does not choose m,t for an arbitrary prescribed N: one must still find m,t with N−N₀ a nonnegative multiple of 4m, with the quotient small enough and in an allowed shell. Choosing m,t is the global burden, distinct from the now exact within-shell test. For the established large-N result in the unrestricted problem see [Brady, Sums of seven octahedral numbers](https://doi.org/10.1112/jlms/jdv061).
