# The 49 square-sum letter as a two-guard Pollock move

November 29, 2026. This joins the [Pell fixed-moment Pollock cards](../pollock_pell_square_letters_20261128/README.md), the [square-sum window from 25 to 32](../erdos_11_23_51_square_sum_25_32_20261129/README.md), and the [prime-square exponent analysis for Erdős 11](../erdos11_exact_density_square_phase_refinement_20261129/README.md). By Pollock we mean the [five-tetrahedral-number conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral). The result is modular coverage with extra exact constraints, not absolute coverage of integers.

**Theorem.** For arbitrary \(a,b,c,d\ge0\) and any residue \(r\bmod 2^a3^b5^c7^d\), infinitely many pairs of positive five-tetrahedral sums \(H,H+49\) have \(H\equiv r\) modulo that modulus. The two lists of five tetrahedral indices have the same sum and the same sum of squares. Just two guard choices \(g=1,-1\) suffice. This strengthens the direct square-label analogy: one exact \(49\)-move has arbitrary simultaneous prime-power address at the primes corresponding to the square-sum window, including parity.

## Walsh derivation and the two guards

Use \(F(x)=(x^3-x)/6\), an ordinary tetrahedral number when \(x\ge2\). For a root \(u\) and an odd guard \(g\), use four offsets
\[
(-g+\varepsilon_1u+\varepsilon_2u+\varepsilon_3 w)/2
\quad(\varepsilon_i\in\{\pm1\},\ \varepsilon_1\varepsilon_2\varepsilon_3=1)
\]
and the fifth offset \(2g\), with \(w=\pm1\). Take \(u\) odd, and add a common sufficiently large integer \(t\) to the offsets. The offsets sum to zero. Their second moment is \(5g^2+2u^2+1\), and the cubic moment is \((15g^3-3g(2u^2+1))/2+3u^2 w\), by summing the sign characters. Changing \(w=-1\) to \(w=1\) therefore raises the height by exactly \(u^2\), with the first two moments unchanged. The old guard \(g=3\) with Pell choices of triples realizes the \(9,16,25\) increments in one fiber; here the guard becomes a modular control, and the odd root \(u\) can be arbitrary.

For \(u=7\) and \(g=\pm1\) the lower height simplifies to
\[
H_g(t)=5F(t)+52t+g-49(g+1)/2 .
\]
The upper is \(H_g(t)+49\), since the square changes only the third moment. In particular \(H_{-1}(-t)=-H_1(t)-49\). This is a relation of polynomial residue charts; to realize actual lists, choose \(t\) large positive after solving the congruences.

## Simultaneous prime-power inversion

- At 2, start with \(t=0,2\bmod4\), giving both parities for either guard. For even \(t\) and \(j\ge1\), adding \(2^{j+1}\) changes \(H_g(t)\) by \(2^j\) modulo \(2^{j+1}\). In the difference of \(F\), the factor \(3t^2-1+3ts+s^2\) for shift \(s=2^{j+1}\) is odd, so division by 6 loses exactly one factor of 2. This lifts to all powers of 2.
- At 3, adding \(3^{j+1}\) changes \(H_g(t)\) by a unit times \(3^j\) modulo \(3^{j+1}\) for every \(j\ge0\), by the same factor, now a unit modulo 3. Start at \(j=0\) (shift 3), then lift to arbitrary powers.
- At 5, \(H_g(t)\) is affine in \(t\) modulo 5 with slope 2, and its derivative is 2 modulo 5 since 6 is invertible there. Ordinary lifting gives all powers.
- At 7, the values of \(H_1(t)\) mod 7 for \(t=0,\ldots,6\) are \(1,4,5,2,0,4,5\), and the derivatives are \(1,0,4,6,6,4,0\). Thus \(0,1,2,4,5\) have regular roots. The sign-reversed guard supplies their negatives, and together they cover all seven residues with regular roots. Lifting works for whichever guard the mod-7 target requires. The mod-2, 3, and 5 constructions work for both guards, so CRT combines the resulting time residues. Periods \(2^{a+1},3^{b+1},5^c,7^d\) suffice due to the denominators in \(F\); increasing \(t\) by their product keeps all residues and makes the two lists positive.

The old \(g=3\) card cannot just be substituted: for \(u=7\), its height polynomial has no values congruent to a power of 2 modulo 7 (the image mod 7 is \(0,3,5\)). This is the same issue identified in the square-sum thread: a square label by itself does not decide which doubling orbit is reached.

## An actual extremal square-phase witness with just five summands

For \(g=1\), \(t=10\), the lists are
\[
(16,10,10,2,12),\quad (17,9,9,3,12),
\]
where both sums of indices are 50 and both sums of squares are 604. Their heights are \(1297\) and \(1346\). The odd lower height has exponent phases \(0,17,16\) modulo \(6,20,21\) for the prime-square tests at \(9,25,49\) respectively. The first phase is disjoint from both others (by parity and mod 3), and the last two intersect once. This is exactly the sharp \(110/420\) blocking pattern from the 25-to-32 square-sum thread, now attained inside a fixed-moment Pollock move. This count is periodic, not the number of legal exponents at \(1297\).

For an exact-integer example with all three failures inside the allowed range, \(t=70126\), \(g=1\) gives the odd height \(287379616888379\), and subtracting \(2,4,8\) hits multiples of \(9,25,49\), respectively. The polynomial family gives infinitely many such examples by CRT; it does not block every exponent. At the smaller anchor \(32+17=49\) the same letter governs the unique dyadic square-sum/totient swap, but the Pollock endpoints are heights separated by 49, not a pair summing to 49.

The limiting issue is absolute height: each fixed congruence line still grows cubically and is sparse. A viable next use is to join this two-guard selector with a height-decreasing move, rather than add more congruence primes and mistake it for an exact inverse.

Run **node replay.js** to check the paired moments, concrete obstruction phases, and local maps at higher prime powers.
