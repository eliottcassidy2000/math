# Odd-modulus Euler products for Collatz returns

## Three layers, not one

For Re(s)>1, the odd-size series is Z_odd(s)=(1−2^(−s))ζ(s)=∏_{p odd}(1−p^(−s))^(−1). The prime sizes are generators, not a substitute for the prime-power tables. The full multiplication table modulo coprime ab is the CRT product of the tables modulo a,b (including zero divisors). A fixed Collatz branch word composes on the same product, with the **same** word in every factor. The table alone cannot pick a branch: x and x+m have identical residues modulo odd m but opposite parity. The branch register for k steps is modulo 2^k.

Take T_ε(x)=x/2 for even x and (3x+ε)/2 otherwise, with ε=±1. A prime or composite table address m=2x−ε has two colors:
`(-1)^x=−ε χ_{−1}(m)`, `(-1)^{T_ε(x)}=χ_2(m)`,
where χ_{−1}(m)=(-1)^((m−1)/2) and χ_2(m)=(-1)^((m²−1)/8). This follows by substituting the four odd residues mod 8. Both characters multiply under composition of table sizes, and every odd square has neutral pair (+1,+1). For an odd residue c modulo 8 the color class Dirichlet series is (1/4) Σ_{χ mod 8} χ(c)L(s,χ). In the negative sheet, T_+(−x)=−T_−(x). The earlier [whole-word basin result](../whole_collatz_basin_words_compact_clocks_20261204/README.md) is compatible: labels on finite trajectories alone do not impose eventual descent.

## Exact return factor

Fix a nonempty word w of length k with r odd steps; optionally assign signs ε_j at odd steps. Its affine map is F_w(x)=(3^r x+b)/2^k. Scan positions j=0,...,k−1, starting b=0. On each odd step set b←3b+ε_j 2^j; on even steps do not change b. Set D=2^k−3^r, which is nonzero and odd. Let R_w(m) count fixed residues of F_w modulo odd m. Then
`R_w(m)=gcd(D,m)·1_{gcd(D,m)|b}`.
The CRT gives multiplicativity and hence exact factorization:
`Σ_{m odd} R_w(m)m^(−s)=∏_{p odd} Σ_{a≥0} R_w(p^a)p^(−as)` (Re(s)>1).
Here the a-th coefficient is p^min(a,v_p(D)) when that minimum is at most v_p(b), and 0 otherwise; v_p(0)=∞. All p∤D contribute the usual odd-zeta factor, with one fixed residue at every power. At each p dividing the reduced denominator of b/D, the factor cuts off immediately beyond a=v_p(b).

An integer realizes a prescribed word iff its residue lies in the word's unique class modulo 2^k. Equivalently 3^r x+b≡0 mod 2^k: the congruence has one solution and actual realization also has one (inductively the two classes at each lift have opposite next parity, because their images differ by an odd number). Thus the rational fixed point b/D, an integer in Z_2, really has the prescribed parity. A positive integer cycle exists for that word iff b/D>0 and the local test at p^v_p(D) succeeds for every p|D. A cyclic shift preserves gcd(D,b), since the new numerator is (a b+e D)/2 with a=1 or 3 and e=0 or ±1, and gcd(a,D)=1. If p enters the denominator, changing the marked origin cannot repair it. This criterion concerns cycles, not divergent orbits.

## Prime tables fail before prime-power tables

For the plus map and w=00010011101, (k,r)=(11,5), D=1805=5·19² and b=5320=5·19·56. The word closes in **every** prime table and every squarefree odd table. At 5 and 19 all residues close; at all other odd primes there is one. At 19² there are no fixed residues. The actual parity-respecting orbit is rational:
`(56,28,14,7,20,10,5,17,35,62,31)/19 → 56/19`.
The Euler factors at 5 and 19 are respectively 1+5^(1−s) and 1+19^(1−s); all others are geometric. Exhaustive check of plus words up to length 16 found this first at length 11, uniquely at that length up to cyclic shifts. The only further example up to length 16, up to cyclic shifts, is the fifth repetition of 001 (fixed point 4/5). Replay: enumerate all masks; keep r>0, D>0, b%D≠0, b%rad(D)=0; for each keep the lexicographically least rotation. Direct enumeration modulo 5,19,95,361,1805 gives fixed counts 5,19,95,0,0.

Any **fixed prime-power depth** can be fooled if repeated words are allowed. For any word with a nonintegral rational fixed point and any depth A, each prime in its denominator is coprime to 6. The affine word acts as a permutation modulo p^A there. Repeat the word a number of times divisible by all those finite permutation orders. On each of those tables the repeated word is the identity, and at every other odd prime power its original rational fixed point already has a residue and remains fixed. Yet repetition does not change the rational fixed point over Q (slope (3^r/2^k)^h≠1). The length-11 example shows that excluding repetitions does not suffice at depth one.

## Aliquot connection: same local factors on a marked start

For a specific integer x define the unscaled return error E=Dx−b. For E≠0 write M for the odd part of |E|. The odd tables in which x closes are exactly the divisors of M. Their finite Dirichlet polynomial is ∏_{p^a∥M}(1+p^(−s)+...+p^(−as)). At s=−1 this gives σ(M), or subtract M for s(M) in aliquot notation. The distinction from the [prime-untouchable test](../prime_untouchable_chanpak_equivalence_test_20261204/README.md): here M must be a dynamically constrained error, and the starting residue must obey the word. This does not turn the aliquot or Chan–Pak conjecture into Collatz.

References: [DLMF Euler products](https://dlmf.nist.gov/27.4), [DLMF character products](https://dlmf.nist.gov/25.15), [Bernstein–Lagarias parity conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf).
