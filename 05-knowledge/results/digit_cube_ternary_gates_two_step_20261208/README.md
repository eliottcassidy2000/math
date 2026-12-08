# Digit cubes: the two nines, the mod-3 gate, and exact two-step landing

This revisits the [Berggren/Petersen digit-cube archive](../micro_macro_descent_atlas_20261205/BOW-TIE-PETERSEN-FERMAT-AND-NINE-CUBE-BASINS.md), the [11-times digit carry replay](../platonic_symmetric_square_radix105_20261206/replay.js), the [3-adic Gaussian 4/3 gate](../gaussian_1105_3315_inert_gate_20261208/README.md), and the [Collatz inverse hexagon](../collatz_two_rail_tetrahedral_carry_20261208/README.md). The main new distinction is between a true congruence factor, a finite recurrent-state statistic, and the set of possible exact preimages.

## 1. There are two natural nines, neither counts the nonfixed points

Let F(n) be the sum of the cubes of the decimal digits of n. The five positive fixed points are 1,153,370,371,407; the nontrivial cycles in forward order are
\[
55\to250\to133\to55,\quad
136\leftrightarrow244,\quad
160\to217\to352\to160,\quad
919\leftrightarrow1459.
\]
Thus **nine attractors**, **15 periodic points**, **ten nonfixed periodic points**. This is the classical cycle classification (see [Grundman–Teeple](https://www.fq.math.ca/Scanned/39-5/grundman.pdf)), independently replayed here. The old proof trapped everything in [1,2916]: for d>=5 digits, 729d<10^(d−1); four digits contribute at most 2916. In fact the next image is in [1,2188]. Below 1000 the bound is 2187, among 1xxx it is 2188, and the 2xxx numbers through 2916 cannot have all last three digits 9, so their cube sum is at most 1978. This is the smallest invariant initial interval absorbing every positive start: it must contain the periodic point 1459, hence 999, hence its image 2187, hence 1999 and its image 2188.

Since d³=d mod 3 and 10=1 mod 3, F(n)=n mod 3. All four nontrivial cycles live on the 1 rail. The nine attractors split **1,6,2** by residues 0,1,2; actual recurrent points split **1,12,2**. In particular every positive multiple of 3 reaches 153. The second natural nine appears one digit finer:
\[
\{n\text{ periodic}:n=1\bmod9\}=\{1,55,136,217,244,352,370,919,1459\}.
\]
The three remaining points on the 1 mod 3 rail are 133,160,250, all 7 mod 9. This nine-point set is *not* forward invariant (55 goes to 250), and is not the old rank-one 3×3 matrix model, which chose a union of entire cycles by hand. There is no periodic point at 4 mod 9. That fact comes from the exact recurrent classification, not from a forbidden one-step transition.

## 2. The strongest genuine congruence register, in every base

For F_b(n) the sum of digit cubes in base b>=2, reduction mod m makes a deterministic quotient of the full map if and only if m divides gcd(b−1,6). In that case the quotient is the identity.

Proof: suppose F_b respects classes mod m. Put m_0 equal to the largest divisor of m prime to b. Multiplying inputs by a large power of b clears the remaining part of m without changing their digit cube sum. Therefore inputs congruent mod m_0 already have equal outputs mod m. Choose a power b^r equal to 1 mod m_0 and larger than y; digit concatenation F_b(b^r x+y)=F_b(x)+F_b(y) then makes the induced map additive from Z/m_0 to Z/m. Since F_b(1)=1, it must be n mod m and m=m_0. Apply this to n=b and, when b>=3, to the digit 2 to get m | b−1 and m | 6 (base two already forces m=1). Conversely d³−d is always divisible by 6, giving the identity whenever the modulus divides both. Thus decimal mod 3 is maximal, and decimal mod 9 is not an arithmetic state for the forward map. A factor of six really is governing the digit congruence; this result is distinct from Gaussian norm valuations or the Collatz hexagon.

## 3. The mod-9 graph is full above each ternary rail

Write epsilon(d) in {−1,0,1} for d mod 3. The digit cube is epsilon(d) mod 9. For any fixed epsilon, the allowable digits realize all three residues epsilon+3j mod 9. For a padded k-digit decimal input, the possible output residues are sums of k signs, spanning [−k,k] modulo 9, and the input residue can independently take any of the three values in the correct rail by varying one digit. The number of ordered residue transitions mod 9 is exactly
\[
3\min(2k+1,9).
\]
So four digits are necessary and sufficient for the full set of 27 transitions. Even transitions from 4 mod 9 to itself exist; they need not be periodic integers. This is the precise separation between local graph and actual dynamics.

For a uniform padded k-digit input the joint residue pair (n,F(n)) mod 9 converges exponentially to uniform on x=y mod 3. This is a convolution of the single-digit pair law. On ambient characters (a,b) mod 9 its Fourier multiplier is 1/10 if a is not a multiple of 3 (digits 0..8 cancel in threes and the extra 9 contributes 1); otherwise it is (4+6 cos(2pi(a+b)/9))/10. Excluding the three trivial-on-the-subgroup characters, the largest absolute multiplier is (4+6 cos(2pi/9))/10. This finite mixing says nothing directly about densities of the eventual basins, whose relevant output is the full integer, not only a residue.

## 4. Choose the exact next height, not just the next residue

**Sharp ternary inverse lemma.** For every integer Y>=16 and every k>=1, every residue r mod 3^k with r=Y mod 3 has a positive literal preimage n (F(n)=Y). This bound is sharp as a uniform lower threshold: Y=15 cannot hit all three compatible residues mod 9. Proof: write Y as t cubes of 2 and Y−8t cubes of 1, with t=0,1,2. This gives input digit sum Y−6t, exactly the three compatible mod-9 classes. All zeros are free. For k>=3 pick any nonzero digit (1 or 2) and slide it in the unused high positions. The powers of 10 run through 1+9Z modulo 3^k because v_3(10^j−1)=2+v_3(j), so that digit programs all refinements of the mod-9 address. For 15, only digits 0,1,2 can contribute and there can be at most one 2, giving at most two mod-9 classes. The arithmetic resembles the [Collatz 3-adic address lift](../collatz_two_rail_tetrahedral_carry_20261208/README.md), but here the landing F(n)=Y is exact at every chosen address.

**Every basin, every compatible progression, in two steps.** Fix a periodic point c and a residue r mod M with r=c mod gcd(M,3). There is a positive n in that progression with F²(n)=F(c). Split M into its 2,5-part and m coprime to 10. Install a finite decimal suffix s that meets the 2,5-part, and take Y=10^t c with t so large that the remaining budget Y−F(s) can buy at least m/gcd(m,6)−1 twos. Beyond the suffix put j digits 2 and Y−F(s)−8j digits 1, at distinct positions whose exponents are multiples of the order of 10 mod m (use order 1 if m=1). Each position reads as 1 mod m. The input residue there is s+Y−F(s)−6j, which runs through the needed coset of gcd(m,6)=gcd(m,3). The cube sum is exactly Y, and F(Y)=F(c) since trailing zeros do not alter digit sums. This proves actual two-step coverage of *every* finite congruence view, not simultaneous representation of the same integer by two different basins.

Yet the integers reaching any one of the nine attractors in at most two steps, even pooled together, have **natural density zero**. On padded k-digit inputs the first output is at most 729k. If the second output is periodic, the first output has at most 1459 nonzero digits, since its digit cubes sum to at most 1459. The number of such possible first outputs is O((log k)^1459). The maximum probability of any single exact first output is O(k^(-1/2)): condition on the positions whose digits are 0 or 1 and on all other digits. Those positions contribute a fair binomial sum; their number is typically at least k/10, with exponentially small exception. The union bound tends to zero. The same bound covers earlier entry because periodic points stay periodic; passing between consecutive powers of ten gives natural density zero. This is the concrete finite-view-versus-density distinction of the old Vitali/tournament and Collatz discussions, with a uniformly bounded entry time and no unproved convergence conjecture. It is not a density claim about entire basins with unbounded entry time.

Replay: node verify.cjs.
