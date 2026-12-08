# Two clock hands, three prime readings: 23, 89, 3851

## The fork at exponent eleven

- Binary: \(2^{11}-1=23\cdot89=2047\).
- Ternary: \((3^{11}-1)/2=\sigma(3^{10})=23\cdot3851=88573\).
- The common factor is exactly 23; \(3\equiv 2^8\bmod23\). Another alias of the exponent is \(F_{11}=89\). The first branch already has a [23-then-89 tournament witness](first25_prime_bank_chanpak_harmonics_mersenne2047_20261208.md). The ternary factorization previously occurs in [odd superperfect-number work](https://math.dartmouth.edu/~carlp/super.pdf#page=14).
- Do not conflate the corresponding modular geometries. The orders of 2 and 3 are respectively (11,11) at 23, (11,88) at 89, (3850,11) at 3851. In the Paley relation \(a\to b\) when \(b-a\) is a nonzero square, dilation by 2 preserves arrows at 23 but reverses them at 3851 (the two primes are 7 and 3 mod 8). Dilation by 3 preserves both, by odd order. At 89, minus one is a square, so this is a Paley graph, not a tournament: doubling preserves it, tripling interchanges edges and nonedges. Compare [the old Paley 23 run](../results/paley_race_p23.out).

## Exact joint-address and recovery theorem

Project \(\mathbb F_p^\times\) onto its subgroup of order 11 by exponent \(e_p\), with \(e_p=0\bmod (p-1)/11\) and \(e_p=1\bmod 11\). For \(p=23,89,3851\) take \(e_p=12,56,1750\) and measure the log in base \(g_p=2,2,3\), respectively. Direct modular powers give the logs of the projections of 2 and 3 as:
\[
\begin{array}{c|rr}
p&2&3\\\hline
23&1&8\\
89&1&9\\
3851&-1&1
\end{array}
\]
Consequently \(2^i3^j\) has address \((x,y,z)=(i+8j,i+9j,-i+j)\) in \(\mathbb F_{11}^3\). The first two coordinates have determinant 1 and range over all 121 pairs; \(z=x-2y\).

The local fold \(a\mapsto g_p^a+g_p^{-a}\) is exactly \(a\sim-a\): the folded value is the coefficient of the monic quadratic with roots \(g_p^a,g_p^{-a}\). With only the first two folds, the relative sign can be lost, leaving 36 signatures. The two possible third addresses, up to global sign, are \(x-2y\) and \(x+2y\). They agree up to sign iff \(x=0\) or \(y=0\). So the third observable restores the relative sign in every ambiguous case, splitting exactly the 25 signatures with both coordinates nonzero. All three give 61 signatures, the joint zero plus 60 global sign pairs. One marked nonzero sign is sufficient to unfold everything.

Multiplying the *log address vector* by 2 means squaring the address, not multiplying the original integer by 2. The operation has one fixed zero and twelve 10-cycles, one on the nonzero portion of each line in \(\mathbb F_{11}^2\); \(2^5=-1\bmod11\), and folding global sign gives twelve 5-cycles. Forgetting the phase altogether gives the twelve lines of \(\mathbb P^1(\mathbb F_{11})\) plus the origin as a separate state. These are three distinct operations: motion, a two-to-one quotient, and an orbit quotient. Ordinary squaring *of a multiplicative unit of order 11* is a permutation, not the fold. The odd cycle and the folded cycle are not tournament path counts merely because the numbers coincide.

## Pythagorean circle and decimal rotation

Put \(u=(m+in)/(m-in)=(m^2-n^2+2mni)/(m^2+n^2)\), with coprime positive \(m,n\) of opposite parity. Then \(u\mapsto u^2\) doubles the angle, \(u\mapsto u^{-1}\) reflects it, and \(u+u^{-1}\) folds the sign of the even leg. Clearing denominators and primitively normalizing after \(u^2\) is essential; it is not generally a single Berggren child. On the full normalized circle the trace obeys \(t\mapsto t^2-2\); the two possibilities above \(\mathbb C\) (or over an algebraic closure) are a unit and its inverse. Circle orders modulo the three primes are \(p-\bigl(\frac{-1}p\bigr)=24,88,3852\). Indeed at a split prime the circle is \(\{(v,v^{-1})\}\) over \(\mathbb F_p\); at an inert prime it is the kernel of the norm \(\mathbb F_{p^2}^\times\to\mathbb F_p^\times\). Only 89 can carry an eleven-phase Gaussian circle. Its primitive triangle is \((39,80,89)\), from \(8+5i\); this particular normalized point cannot be evaluated mod 89 because its hypotenuse vanishes. To exhibit a circle packet there instead place \(i=34\) and use split coordinates \((2^j,2^{-j})\) in the norm-one torus, with the fold equivalent to \(2^j+2^{-j}\) up to scaling of the real coordinate.

On the consecutive-leg rail for odd leg \(p\), the hypotenuse is \((p^2+1)/2\). At 23 this gives \((23,264,265)\) with \(265=s(200)\), recovering the [aliquot 200 control](four_against_one_cubic_aliquot_200_20261208.md). At 89 it gives \((89,3960,3961)\), with \(3961=17\cdot233\); at 3851 it gives \((3851,7415100,7415101)\), with prime hypotenuse (trial division through its square root). The 23/89 product already leads to \((15,112,113)\): the two prime factors sum to 112, and \(\sigma(2047)-2047=113\).

For the decimal example, rotation multiplies a padded four-place word by 10 modulo 9999. The words \(3851,8513,5138,1385\) all have digit root 8 and all have first cube sum 665. The digit root is constant on the rotation orbit but coarser than it: 89 has the same root 8 and runs to 407. In contrast 23 and 3851 both reach 134 and then \(92\to737\to713\to371\). Twin 3853 has Zeckendorf expansion \(3851+2\) without an adjacency conflict, but takes \(3853\to691\to946\to1009\to730\to370\). Here \(3851=2584+987+233+34+13\), \(23=21+2\), and 89 is a single Fibonacci cell. The 3-site sign is the same information-retention issue in the [vortex and rational-cycle note](vortex_solfeggio_digit_cubes_rational_cycle_harmonics_20261208.md), but a different action and a different quotient.

## Physical tournament return

A strong ten-vertex tournament has exactly 3851 Hamiltonian paths. Zero-based outgoing bitmasks:
\[
(1014,92,112,549,8,786,952,62,158,406).
\]
Counts by last vertex are \((133,411,400,133,1427,261,219,322,305,240)\); counts by first vertex are \((1207,275,245,133,133,321,342,352,372,471)\). These follow from the subset recurrence \(d(S,v)=\sum_{u\in S\setminus\{v\}:u\to v}d(S\setminus\{v\},u)\) with singleton base 1 and agree with explicit path enumeration. Every vertex reaches all ten vertices. The endpoint feature recovers marked 133 on each side without changing the prime total. There was already an [archived appearance as a prime orbit count](../results/chanpak_waves_20261113/scripts/w60_receipts.txt); this certificate is for actual paths, without a minimal-order assertion. Ordered joins with the documented 23 and 89 carriers now physically realize both branches of the fork, respectively on 13 and 16 vertices. This is one paired construction, not a universal height selector for Chan–Pak.

A further archival resonance: [THM-3851](../../01-canon/theorems/THM-3851-tricuspidal-quartic-rank-two-two-place-tradeoff.md) uses a reciprocal-cubic normalization with two marked points at infinity. The shared mathematical move is to retain the discarded root information, not a claim about the numerical value of the theorem label.
