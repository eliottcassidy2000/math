# The eight-state table carry and the prime-three gate

This extends the [signed mod-eight table clock](../chanpak_collatz_norm_clock_20261115/TABLES.md), [mod-eight torsion readers](../collatz_torsion_mod8_channels_20261203/README.md), [tournament multiplication tables](../collatz_modular_multiplication_tournament_classes_20261127/README.md), and [the universal 27-mod-81 family](COLLATZ-27-RECORD-BASIS-AND-OFF-DIAGONAL-POWERS.md).

## 1. What division by six actually reads

In an even-center multiplication table write its odd modulus as m=8d+ε, ε=±1. The two old complementary center entries are 2d and x=6d+ε. Thus d=(x−ε)/6. For any positive odd x prime to 3, exactly one ε is legal (its residue in {+1,−1} mod 3). At x=1 the positive-sign table m=1 is the degenerate excluded board. The two positive odd Collatz magnitude rails are
\[
4d+\varepsilon \xrightarrow{\,3t-\varepsilon,\ v_2=1\,} x
\ \xleftarrow{\,3t+\varepsilon,\ v_2=2\,}8d+\varepsilon .
\]
The exponents are exact because x is odd. This is the shallow reverse chart, not an assertion that every odd-to-odd step has one of those two exponents.

For the eight-state address d mod 8 one needs x mod 48, not x mod 8: the prime-three side of CRT selects ε from x mod 3 and the binary side supplies (x−ε)/2 mod 8 from x mod 16. Multiply by 3, the inverse of 3 mod 8, to obtain d mod 8. All 16 unit residues mod 48 occur, with one octet per sign.

### Exact carry group, not three independent XOR switches

Multiply two target addresses x=6d+ε and y=6e+η. The sign of xy is εη and its address is 6de+ε e+η d. In sign-normalized coordinates h=εd and j=ηe, the octal rule is simply
\[
h*j = h+j+6hj\pmod 8,
\qquad 1+6(h*j)=(1+6h)(1+6j)\pmod{16}.
\]
Hence the eight-state group is U(16)≅C4×C2, not C2³. Write 1+6h=5^s(-1)^t mod16 for s mod4 and t mod2. In h order 0,...,7 the pairs (s,t) are
\[
(0,0),(2,1),(3,0),(3,1),(2,0),(0,1),(1,0),(1,1).
\]
All orders in this table are exact; e.g. 6 corresponds to 5 and has order four. The prime-three sign is an independent C2 via CRT. The two supplementary quadratic characters on the **normalized** value 1+6h see only its residue modulo 8, merging h with h+4. They cannot see the internal carry of the four-cycle. In general h modulo 2^k with the same law is U(2^(k+1)); for k>=2 this is C2×C_(2^(k-1)). This is a multiplication law for table addresses, *not* the arithmetic dynamics of successive Collatz arrows.

## 2. The prime-three gate can cover the entire odd graph, even from a contracting octal row

Write U(n)=(3n+1)/2^a for a=v_2(3n+1), on positive odd n. For any odd y prime to 3 and n=(2^a y−1)/3, the shallow exponents give n≡3 or 7 mod 8 at a=1, and n≡1 at a=2. Every a>=3 instead gives n≡5 mod 8. Conversely an integer predecessor in the 5 row has a>=3. This means the earlier global reduction can be placed entirely in an **easy**, immediately contracting row.

**Sharp one-jump bank.** Every odd y prime to 3 has a predecessor satisfying both n≡27 mod81 and n≡5 mod8, i.e. n≡189 mod648. Solve
\[
2^a y=82\pmod{243},\qquad 3\le a\le164.
\]
The 162 exponents here exhaust one period of the primitive root 2 mod 243. Each exponent serves exactly one unit residue y mod243, so any fixed bank for this target class requires at least 162 exponents; the interval is optimal, including its largest allowed exponent. The target y=385≡142 mod243 requires a≡164 mod162; its smaller candidate a=2 misses the octal row. Every start in the class shrinks by a factor at most (3+1/189)/8 on the first odd jump. Nevertheless convergence on this class is equivalent to full Collatz: all the difficult targets reappear as landings. This cleanly separates cheap local descent from the missing continuation bound. For a higher binary precision, imposing n≡−1/3 mod2^k is just a lower cutoff a>=k, and one full prime-three period after that cutoff still suffices.

**If by “prime part” one means prime starts, there is also a structural obstruction.** For every odd square y=s²>1 coprime to 3, a legal plus predecessor requires even a. Then
\[
n=\frac{(2^{a/2}s-1)(2^{a/2}s+1)}3.
\]
Here s>=5, both factors exceed 3, and just one is divisible by 3, so n is composite. Thus not even a single prime can enter those infinitely many targets in one odd jump. The prime 3 works as a modulus, not as a blanket primality condition on the lifted starts. The negative-sheet sign changes the congruence on a and does not have this same difference-of-squares factorization.

## 3. Why finite multiplication tables cannot force descent

For sign ε=±1 on positive magnitudes let Tε be n/2 on even n and (3n+ε)/2 on odd n. On a consecutive odd run the centered coordinate u=n+ε obeys u'=(3/2)u: each step consumes one factor of 2 and gains one factor of 3. For fixed finite observer moduli with odd least common multiple M and maximum 2-adic precision k, take
\[
n=2^{L+k} M t-\varepsilon\qquad(k\ge1,\ t\ge1).
\]
Then for 0<=j<=L,
\[
n_j=3^j2^{L+k-j}Mt-\varepsilon\equiv-\varepsilon\pmod{2^k M}.
\]
By taking t large, all steps grow strictly. Thus one can hold the **entire finite observed state fixed** for an arbitrarily long legally growing run, even with any prescribed finite collection of odd prime-power tests. This does not create an infinite positive run: for a fixed integer the power of 2 runs out. It rules out a strict descent ranking on these clock states alone. It is consistent with the [classical 2-adic parity conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf): coding a finite word is not the Archimedean inequality required for descent.

The unbounded centered carry gives exact data beyond the finite clock. On the plus sheet let r=v_2(n+1)>=1, w=(n+1)/2^r odd. The full first odd run followed by all ensuing even steps lands at
\[
n=2^r w-1,\qquad y=(3^r w-1)/2^b,\qquad b=v_2(3^r w-1).
\]
Here the only unresolved comparison at this run is exact:
\[
y<n\quad\Longleftrightarrow\quad (2^{r+b}-3^r)w>2^b-1.
\]
For any fixed r and proposed b>=1, w≡3^(−r)(1+2^b) mod 2^(b+1) makes b exact. This can be prescribed independently of any finite odd modulus on w by CRT. The 3-adic channel can certify an inverse landing but cannot by itself force b to repay the real growth of r.

An exact control: a Mersenne start n=2^r−1 has w=1. For odd r, b=1; for even r, b=2+v_2(r). Its first complete block is flat at r=1, descends at r=2,4,8, and rises at every other r. Direct check handles r<=9; for even r>=10, 2^b<=4r<(3/2)^r, and odd r>=3 already has (3/2)^r>2. So 2,4,8 appear as block exceptions for a provable valuation reason, not because their twin-prime or tournament analogues transfer a theorem.

## 4. Three shortcut bits and the ternary landing addresses

For reference the full three-step block on n=8q+r has output 3^s q+c where s is the weight of the recorded parity word. These can be checked with q=1 and symbolic slope or by substitution.

| r | plus word | plus output | minus word | minus output |
|---:|:---:|---:|:---:|---:|
|0|000|q|000|q|
|1|101|9q+2|111|27q+1|
|2|010|3q+1|011|9q+1|
|3|110|9q+4|100|3q+1|
|4|001|3q+2|001|3q+1|
|5|100|3q+2|110|9q+5|
|6|011|9q+8|010|3q+2|
|7|111|27q+26|101|9q+7|

These are three *shortcut steps*, not three odd-to-odd steps. The number of factors of 3 in the affine output coefficient is exactly the number of odd branches. The residue c mod 3^s checks which backwards block is legal. None of these finite blocks governs the independent higher carry. Any proof built here needs a bound forcing a future even repayment on actual integers, or equivalently a relative bound below the prescribed unit landing rather than below an arbitrarily enlarged inverse lift.
