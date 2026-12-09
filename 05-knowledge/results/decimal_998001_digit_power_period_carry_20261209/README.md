# The 998001 deficit and the basin-changing carry

Sources in the archive: [decimal near-square/aliquot atlas](../session82_decimal_aliquot_square_sum_20261028/README.md),
[the nine positive decimal cube attractors](../decimal_cube_divisor_alphabet_collatz_independence_20261204/README.md),
[exact digit-power placement](../digit_cubes_tournament_moment_register_20261208/README.md)
and [marked Rule 30 memory](../rule30_order5_cube_order6_reflection_20261209/README.md).
The [998001 decimal itself](https://oeis.org/A384627) is familiar.
The results below distinguish blocks, prefix integers, and digit-power weights.

## Block period and its single defect

For even \(B\ge4\), \(M=B-1\), consider \(1/M^r\), \(r\ge2\), in
base B. The order of B modulo \(M^r\) is \(K=M^{r-1}\):
at each prime p of M, the identity
\(v_p(B^h-1)=v_p(M)+v_p(h)\) follows by lifting the exponent.
Thus the long division goes once through all remainders \(1+Mu\)
for \(0\le u<K\). Its block there is \(\lfloor B(u+1/M)/K\rfloor\).
The count of block j is
\[
 \lceil(j+1)K/B-1/M\rceil-\lceil jK/B-1/M\rceil .
\]
For even r, \(K=BQ-1\): each block occurs Q times except \(B-2\),
which occurs Q−1 times. For odd r, \(K=BQ+1\): each occurs Q
times except 1, which occurs Q+1 times. These follow because the
fractional corrections change at j=B−1 and j=2 respectively.
This is a signed one-block correction for **any** weighting.

For \(B=b^k\), the order of b modulo M is k since smaller positive
powers minus one are strictly between zero and M. The period is
therefore kK ordinary symbols. At B=1000 the clocks have separate
CRT levels 27 and 37 since M=999=27·37. The square and cube
denominators 998001 and 997002999 have 999 and 998001 blocks,
or 2997 and 2994003 decimal digits. The older \(1024=1000+24\)
comparison translates the even-power omitted block from 998 to
1022 at block base 1024; the odd-power extra block stays 1.
One can extend full-grid frequency to odd B if \(B=1\bmod4\).
If \(B=3\bmod4\) and \(r\ge3\), the 2-adic order is shorter:
\(2^{\max(1,r-v_2(B+1))}\), times the odd order \(M_{\rm odd}^{r-1}\),
so no full-grid assertion applies in general.

## Window memory and the prefix carry

A window of \(\ell\) blocks reads \(\lfloor B^\ell(u+1/M)/K\rfloor\).
If \(B^\ell\ge K\) different u have different reads; otherwise
pigeonhole applies. Thus the minimum universally separating window
length is \(\lceil\log_B K\rceil\): one block for the square,
two for the cube. To recover time from u, lift one radix-M
digit at a time using \((1+M)^{M^j}=1+M^{j+1}\bmod M^{j+2}\)
for odd M, proved by the binomial theorem and induction.

If \(X_n\) is the integer spelled by the first n blocks and
\(R_n\) the remainder, then \(M^rX_n+R_n=B^n\).
The next radix-M digit above the remainder in \(B^n\bmod M^{r+1}\)
is \(X_n\bmod M\). Consequently \(X_{n+K}=X_n+1\bmod M\):
the blocks repeat but the accumulated prefix advances.
For r=3 write \(R=1+Ma+M^2c\). The emit and update are
\[
 d=c+\lfloor(c+a+\mathbf1_{a=M-1})/M\rfloor,\quad
 (a,c)\mapsto (a+1,c+a+\mathbf1_{a=M-1})\bmod M .
\]
On each fixed-a row precisely one block is unavailable; 1 is the
only block that no row misses. This explains the surplus directly.

## Prefix basins and the 991 carry

At even power r=2 the blocks are \(0,1,\ldots,M-2,M\).
For decimal widths the prefix integer mod 3 is
\(\ell(\ell-1)/2\) until the last block, and the last replacement
makes the full prefix 1 rather than 0. Thus no positive prefix
within the first square period can land in the residue-2 decimal
cube basins (371 and 407). At width three the other seven
are all hit by block 29.

For the cubed denominator at width three, all nine are hit by
block 46. At zero-based n=45 the triangular register is
\(c=\binom{45}{2}=990\), \(a=45\); the emit is 991 rather
than 990. This one-unit change sends the prefix cube weight
18072 (basin 153) to 18073 (basin 160). This last basin is the
only one absent before that block. At every width k>=4, the
first 66 blocks are the uncarried triangular sequence
\(\binom n2\), since \(\binom{66}2<10^k-1\), and that shared
prefix visits all nine by block 66. At widths one and two
the replay finds respectively seven on the full cubed period
and all nine by block 88.

Reading the denominators as integers is another operation:
\(C((10^k-1)^2)=729k-216\), \(C((10^k-1)^3)=1458k-378\).
Both seed integers reach 153, as does every positive power
of \(10^k-1\), by conservation mod 3 and the known cycle list.

## Whole periods as universal digit-power selectors

For decimal cubes the whole-alphabet block sum is
\(A_k=2025k10^{k-1}\). The square-parity period has weight
\(QA_k-((k-1)729+512)\); the cube-parity period has \(QA_k+1\).
At k=3 the weights are 605530 and 606285001. Both are 1 mod 27
(and indeed for any k), but mod 999 the entire even and odd
r rails are respectively 136 and 892. The first coincides
with a two-cycle representative without making it the
basin: a single 998001 period itself enters basin 55.

Let S be the digit-e-power weight of a word. Whenever gcd(S,9)=1,
repeating the word can select every positive cycle of the
decimal digit-e-power map in at most three steps. Given a
periodic point R, take \(A=10^jR\) at least as large as s,
the part of S coprime to 10. Build Y with exactly A ones in
distinct high positions, so the 2- and 5-parts of S divide Y.
Modulo s choose the positions in phases giving powers of 10
equal to 1 or 10. Putting t of the ones on the latter phase
gives \(Y=A+9t\bmod s\); some \(0\le t\le A\) makes it zero
since 9 is invertible. Then m=Y/S repetitions have first
power-sum Y, second A, third the successor of R. The phase
placement is possible in arbitrarily high positions by
periodicity; s=1 needs no placement condition.

For three-digit blocks, every reciprocal exponent r>=2 and
every digit power e>=1 satisfies the gcd condition. The
complete-alphabet digital weight is \(300\sum_{d=0}^9d^e=0\bmod9\),
since the inner sum is zero mod 3. Omitted 998 has digital
weight \((-1)^e\bmod9\); surplus 001 has weight 1. This gives
\(S=(-1)^{e+1}\bmod9\) for even r, and 1 for odd r.
The replay also finds the least numbers of period repetitions
to reach each of the nine cube basins for both denominators.
Nothing here implies a basin-density limit or Collatz convergence.
