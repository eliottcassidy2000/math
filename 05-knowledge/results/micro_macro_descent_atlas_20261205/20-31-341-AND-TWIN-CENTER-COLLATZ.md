# The 16↔25 exchange, the 31-clock, and a twin-center obstruction

## 1. One swap, two different conserved quantities

The [square-sum work at size 15](../simplex_tournament_mod18_20261205/EQUI-DEHN-19-27-8-9.md) gives the Hamilton path
\[
8,1,15,10,6,3,13,12,4,5,11,14,2,7,9 .
\]
Cut at vertex 12. The two seven-edge halves have respective \((9,16,25)\) histograms \((2,3,2)\) and \((2,4,1)\): the discrepancy is exactly one 25-edge in place of a 16-edge. On an unbounded integer chart the shell involution is \(R_b(x)=b-x\). Successive square shells generate the translation \(R_{(u+1)^2}R_{u^2}(x)=x+2u+1\), and the opposite order gives its inverse. At \(u=4\) the shift is 9; in the finite graph a reflection is usable only when both vertices exist and are distinct. Consecutive doubled labels instead give shift 2; along consecutive *dyadic iterates* \(x\to2x\) the displacement is \(x\). These are three distinct ways of reading “consecutive.”

The divisor transform makes this particular square exchange invisible to \(\sigma\):
\[
\sigma(16)=1+2+4+8+16=31=1+5+25=\sigma(25).
\]
For \(m\) prime to 10, the actual replacements \(16m\leftrightarrow25m\) preserve \(\sigma\) but \(s(16m)-s(25m)=9m\), where \(s(n)=\sigma(n)-n\). The shell swap moves the first moment by 9; the aliquot swap moves it by \(9m\) with reverse sign to the input change. These are exact identities, not identifications of graphs.

In fact **20 is the only \(2^k p\), with \(k\ge1\) and \(p\) an odd prime, whose square's two local divisor factors agree**. The equality becomes
\[
2^{2k+1}-1=p^2+p+1\quad\Longleftrightarrow\quad (2p+1)^2+7=2^{2k+3}.
\]
The [Ramanujan–Nagell theorem](https://projecteuclid.org/journals/arkiv-for-matematik/volume-4/issue-5/The-diophantine-equation-2nx27/10.1007/BF02591625.full) has positive square roots \(1,3,5,11,181\). Only 11 gives an odd prime \(p\ge3\), and it gives \(k=2\). Thus \(20^2=16\cdot25\), \(\sigma(400)=31^2=961\), \(\sigma(20)=7\cdot6=42\), and \(s(400)=561=3\cdot11\cdot17\). This supplies a uniqueness route complementary to the [earlier aliquot square rigidity](ALIQUOT-20-PROJECTIVE-400-AND-FERMAT-32.md), which was scoped to \(s(n)=n+2\). At the genuine center 6 of the prime pair (5,7), the [quadratic clock](EXPONENTIATION-TRIANGLE-AND-PUNCTURE-PRIMES.md) has initial label \(6-1=5\) and first numerator \((6-5)^2-32=-31\). The sign is forced by the normalized one-step clock, not added to an unsigned divisor identity by convention.

## 2. The p²qr extension is an exact affine recursion in a divisor observable

The [source–sink tournament](../source_sink_fano_seven_divisors_20261201/README.md) realizes an induced extension \(385\to2695=7^2\cdot5\cdot11\). Its proper interior divisors have exponent-layer split \(7+3\): seven nonempty squarefree labels, plus \(49,245,539\). Keeping the same two unrepeated primes and allowing all repetition depths gives a second invariant. For \(p,q,r\) distinct primes, \(N_j=qrp^j\), and \(S=(q+1)(r+1)\), one has
\[
s(N_{j+1})=p\,s(N_j)+S,\qquad s(N_j)+S/(p-1)=\bigl(S-qr+S/(p-1)\bigr)p^j.
\]
This follows by subtracting \(p\sigma(N_j)\) from \(\sigma(N_{j+1})\), before subtracting the inputs. At \(p=7,q=5,r=11\), \(S=72\), \(\sigma(N_j)=12(7^{j+1}-1)\), and \(s(N_j)+12=29\cdot7^j\). So \(17\to191\to1409\) is the actual aliquot-output sequence along \(55\to385\to2695\). The first two positive repetition stages have prime outputs, but primality does not persist: \(11\mid s(N_j)\) for \(j\equiv9\bmod10\), \(31\mid s(N_j)\) for \(j\equiv10\bmod15\).

The unexpectedly useful joint modulus is **341**:
\[
7^3-2=341=11\cdot31,\qquad 7^3-1=342=6\cdot57,\qquad 7^3+57=400 .
\]
Hence three repeated-prime layers double the centered aliquot readout modulo both 11 and 31. Its periods are 10 and 15 on the two factors, and 30 on their product: \(7^3\equiv2\) and \(7^5=-1\bmod11,\;7^5=5\bmod31\). The base-2 order modulo 341 is 10, so the composite 341 satisfies \(2^{340}\equiv1\bmod341\). The two zero residue classes for \(s(N_j)\) never coincide since they disagree modulo 5. This relates the actual primes 5,7,11 of the tournament construction to the aliquot 31 and the PG(3,7) point count. The mod-341 intertwining is on an observable; it does not transport Hamiltonian paths or Moore adjacency.

## 3. A positive reduction to centers, and a negative result about keeping only twin centers

Use ordinary Collatz \(C_+(x)=3x+1\) on odd inputs and halving on evens; write \(C_-\) for \(3x-1\) with the same even branch. A center here is a positive multiple of six, with neighbors one below and one above.

**Center reduction.** Every positive integer is reached from a center by ordinary Collatz if it is odd; for arbitrary inputs it suffices to reduce to the odd part. If \(n\) is odd and \(3\mid n\), start from \(2n\). Otherwise pick the unique \(a\in\{1,\ldots,6\}\) with \(2^a n\equiv1\bmod9\), using that 2 has order six. Then \(x=(2^a n-1)/3\) is positive, odd and divisible by three. The center \(2x\) reaches \(x\), then \(2^a n\), then \(n\), in at most eight steps. For the minus map replace \(1\bmod9\) by \(-1\bmod9\) and use \(x=(2^a n+1)/3\). These are actual integer trajectories. In particular convergence for all starts is equivalent to convergence for all centers (for the minus map, to entry into the union of its three known positive cycles, when that is the conjecture under study).

**Both-composite-center equivalence.** This exact reduction survives if both neighbors of the center must be composite. Given the center \(2x\) just constructed, pick any primes \(\ell_-\mid2x-1,\ell_+\mid2x+1\). Replace \(2x\) by \(2^b x\), with \(b\equiv1\) modulo the least common multiple of the orders of 2 at those primes, and \(b\) sufficiently large. Both chosen divisors persist and are proper, and the trajectory just acquires extra halvings. Thus Collatz is equivalent to its restriction to centers with **both** neighbors composite. This is not a claim about the distribution of primes.

**A Fermat cover that blocks access from every true twin center.** Once an odd step is taken, either signed map is in the nonzero lanes mod 3 and never leaves them. So a center that visits an odd multiple of 3, \(n\), must literally be \(2^b n\), with \(b\ge1\). Four Fermat primes and the first split Fermat number block these candidates at *every* \(b\), for a whole arithmetic progression of \(n\). Use the following congruences on \(n\); the role of the two factors of \(F_5=641\cdot6700417\) is to block the last two branches separately.

| Divisor \(P\) | \(n\bmod P\) | Blocked exponents \(b\) (relative to the shift \(9\)) |
|---:|---:|---|
| 5 | 4 | \(b-9\equiv1\pmod2\) |
| 17 | 2 | \(b-9\equiv2\pmod4\) |
| 257 | 8 | \(b-9\equiv4\pmod8\) |
| 65537 | 32769 | \(b-9\equiv8\pmod{16}\) |
| 641 | 128 | \(b-9\equiv16\pmod{32}\) |
| 6700417 | 1688191 | \(b-9\equiv0\pmod{32}\) |

For each row \(n\equiv\pm2^{-j}\bmod P\) where \(j\) is the relevant center of its exponent class (10,11,13,17,25,9). The signed orders of 2 (least positive exponent giving either sign) are respectively 2,4,8,16,32,32, so the row forces \(2^b n\equiv\pm1\bmod P\). The exponent classes partition the integers. Add \(n\equiv3\bmod6\). Exact CRT gives
\[
n=57\,999\,387\,290\,443\,599+
36\,893\,488\,147\,419\,103\,230\,t,\qquad t=0,1,\ldots .
\]
Every value is larger than the divisors. Consequently **no orbit from a true twin center can reach any of these \(n\)**, for either sign, even if twin primes are infinite. This is an access obstruction, not a nontermination example. In the specific signed-order cover that uses at most one prime factor from each of \(F_1,\ldots,F_{m-1}\), the occupied fractions add up to \(1-2^{1-m}\). One factor of \(F_m\) adds only \(2^{-m}\); two are necessary, and are sufficient by partitioning the last remaining class into two. This explains why the split at \(F_5\) matters here, rather than merely furnishing two convenient large divisors.

## 4. Nonzero mod 3: the remaining selector and its first obstruction

The previous obstruction is on the lanes Collatz leaves after any odd jump. For a genuinely recurrent lane, let \(n>5\) be an odd multiple of 5 with \(3\nmid n\). If a multiple-of-six center reaches \(n\) using exactly one odd step, its odd part is \(x=(2^a n-1)/3\) for some \(a\ge1\). Then \(2x\equiv1\bmod5\), so \(2x-1\) is composite (the equality case is \(x=3,n=5\)). For the minus map \(2x\equiv-1\bmod5\), so the upper neighbor is composite. This refutes a one-odd-step selector restricted to the *least even lift* \(2x\); it does not refute higher dyadic lifts \(2^b x\) with variable \(b\), or multistep lifts.

There is a stronger two-knob obstruction on the nonzero lanes. Fix any \(B\ge1\), and let
\[
K_B=\prod_{b=1}^B(2^b+3).
\]
It is odd and prime to 3. For every sufficiently large odd multiple \(n\) of \(K_B\) prime to 3, **no true twin center can reach \(n\) with one odd step and at most \(B\) initial halvings**, no matter how many halvings come *after* the odd step. Indeed, for the candidate center \(2^b x\) use any prime \(P\mid(2^b+3)\). In the plus map \(3x=2^a n-1\) gives \(2^b x\equiv1\bmod P\), and in the minus map it gives \(-1\bmod P\). For sufficiently large \(n\) the blocked neighbor is larger than \(P\). For \(P=5\) this argument already blocks every odd \(b\), not just \(b=1\). On the other hand, no finite collection of primes *dividing \(n\)* can block all \(b\) by this device: at common multiples of their orders of 2 the necessary congruence \(2^b\equiv\pm3\bmod P\) is false. This is a genuine need for adaptivity of the lift, not a finite sieve run that lacked enough cases.

For contrast, the **twin-prime conjecture in every admissible arithmetic progression of centers** (stronger than plain infinitude) would give a finite-shadow theorem. Fix any odd \(n\) prime to 3 and any binary depth \(L\ge1\). With the plus exponent \(a\) chosen above, vary \(n'=n+9\cdot2^L t\). Its center is \(2(2^a n-1)/3+6\cdot2^{a+L}t\). The two prime forms center \(\pm1\) are admissible: no forbidden residue at 2 or 3 and at most two at every other prime. The progression hypothesis would give infinitely many genuine twin centers that land on **some** such \(n'\), which copies the first \(L\) shortcut parity steps of \(n\). Yet the same progression unconditionally has infinitely many \(t\) with both neighbors composite: independently assign the two factors modulo two new primes not dividing the slope. Neither membership nor a full return can be read from the finite binary shadow. In particular even this strengthened twin-prime assumption does not force a hit at the prescribed \(t=0\). The missing operation for an implication to Collatz is a globally valid backward selector in the nonzero lanes, or a comparison estimate transferring certified retreat from a twin-seeded shadow to the actual integer. Density-one information, such as [Tao's almost-bounded-orbit theorem](https://arxiv.org/abs/1909.03562), does not by itself provide that operation. No implication between the bare open conjectures is claimed here.