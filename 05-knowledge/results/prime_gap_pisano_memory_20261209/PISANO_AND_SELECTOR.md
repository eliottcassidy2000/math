# The unchanged wheel and its independent Pisano phase

Use F=U+S as the design prompt: retain the unchanged unit-sieve structure U, and separately record the phase or carry S introduced by a squared prime. This does not identify that notation with a new assertion about earlier decompositions.

Let M=[[1,1],[1,0]], and pi(m)=ord(M mod m), the least Pisano period. A start n has exact Fibonacci state M^n, equivalently two successive Fibonacci residues. To keep both the arithmetic address n mod m and this state, the minimal clock period is L(m)=lcm(m,pi(m)). To keep only the unit wheel, use rad(m) instead of m in L, a different quotient. Squaring a prime never adds a forbidden wheel slot: the candidate word on the larger address space repeats the old one. It can nevertheless add independent phase memory.

| modulus | Pisano period | joint arithmetic/state period |
|---:|---:|---:|
| 30 | 120 | 120 |
| 60 = 2²·3·5 | 120 | 120 |
| 90 = 2·3²·5 | 120 | 360 |
| 150 = 2·3·5² | 600 | 600 |
| 210 | 240 | 1680 |
| 420 | 240 | 1680 |
| 630 | 240 | 5040 |
| 1050 | 1200 | 8400 |
| 1470 | 1680 | 11760 |

Here pi(2),pi(3),pi(5),pi(7)=(3,8,20,16). Exact lifting matrices at p² are M^pi(p) modulo p²:
(3,2;2,1), (7,3;3,4), (21,15;15,6), (29,7;7,22) respectively.
Each equals I+pA with A not zero mod p; its order in the kernel of reduction is p, from binomial multiplication mod p². The CRT then gives the table (the classical framework is [Wall's Fibonacci Series Modulo m](https://doi.org/10.1080/00029890.1960.11989541)). In particular 30→90 **does not** enlarge the Fibonacci period, yet it triples the joint period. The square of 2 is already read by the old clock, the square of 3 adds only arithmetic-address memory, and the square of 5 adds dynamical phase. On the 210 wheel, squaring 7 adds both, though one copy of the 7 factor in pi(1470) was already present in the old joint clock.

## Keep physical gap and skipped slots as separate variables

For an ordered ending pair (a,b), record each pair of admissible sites at positive candidate distance k≤phi(W) by u^(k−1) z^g, where g is its positive physical gap including the wrap if necessary. Let P_ab(u,z) be the numerator polynomial for a period. The retained transition generating function per period is
\[
 \mathcal N_{ab}(t,z)=\frac{t^2 P_{ab}(u,z)}{1-u^{\varphi(W)}z^W}.
\]
The denominator is exactly the cost of adding a complete empty lap. At z=1 one recovers old renewal currents. At z=M mod m the formal substitution stores the Fibonacci transport M^g; equivalently use z as the generator of the finite cyclic phase group of order pi(m), then project linearly onto any desired phase. In the group ring the geometric denominator has a finite numerator over 1-u^(phi(W)·h), with h=pi(m)/gcd(W,pi(m)), so the chart needs exactly h lap phases. One should balance currents on the lifted state graph before forgetting the phase. Taking a single nontrivial Fourier character first need not produce a conserved ordinary current on the four endings.

In the two-million sample, each nonzero contribution to x has physical gap at most 114. Hence the Pisano state modulo 30 (period 120) distinguishes the complete measured x-gap histogram by itself. At arbitrarily large cutoffs add a lap counter to avoid identifying g with g+120. This is a lossless finite tape and a precise reason not to interpret a finite modulus as an absolute gap bound.

## How the same hidden digit couples to Chan–Pak

Reuse the two physical boards in [the 19→23 joint selector](../chan_pak_second_gap_interaction_lift_20261209/JOINT_SELECTOR.md). There a=a0+3i,b=2+3j and the two normalized output residues determine i,j modulo 7^k uniquely. Ask to prescribe Fibonacci transport M^a,M^b as well.

* Modulo 210 the Pisano period is 240. Once a0 and the b rail are fixed, each exponent can have any permitted clock phase independently of output residues: prescribing a or b mod 240 means prescribing i or j mod 80. This is coprime to 7^k.
* Modulo 1470 the Pisano period is 1680. The nontrivial phase now asks for i,j mod 560=80·7. The first 7-adic output digit **already fixes** that extra mod-7 phase. All compatible clock phases can still be chosen by CRT; incompatible ones are genuinely impossible within the marked family. The witness is M^240≡I+7(4,1;1,3) mod49, a nontrivial seven-state return, not an adjustment to the underlying candidate wheel.

Thus the first digit remains independently selectable at the unramified-sized clock, and becomes a shared address at the squared clock. A phase match here is exact, but not a bound on the absolute height of a tournament witness. For Collatz the same warning appears in the prior two-rail shadow: a common finite address only becomes a real meeting when the integral corrections match. In an arithmetic-geometric lift this argues for retaining the phase transport and the integer lap separately; the elementary integral transfer formula is not a shtuka over Spec Z.
