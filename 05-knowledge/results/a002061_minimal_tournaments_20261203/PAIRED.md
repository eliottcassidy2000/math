# Eight marked reversals giving seven times an A002061 count

**PROVED with exact finite certificates.** Let \(A(n)=n^2-n+1\). For every integer \(k\ge1\), put \(x=2^k\) and \(n=64x+23\). Two strong tournaments on the same \(2k+13\) labeled vertices have ordinary Hamiltonian counts \(A(n)\) and \(7A(n)\). The eight comparisons to reverse have fixed labels inside one ten-site set at every size. Growth from \(k\) to \(k+1\) inserts one vertex on each side. At 15 vertices the counts are \(22,651\to158,557\). At 33 they are \(4,297,916,923\to30,085,418,461\). Both lower heights are prime. These orders are constructive upper bounds.

## The construction

Take a transitive left block, a nine-site tournament \(D\), and a transitive right block in that ordinal order. Add an apex \(v\). In the outer blocks let bit 1 mean the apex beats the site. Use the left word \(10^k\) and right word \(1^{k+1}0\). The apex reaches the first site, and the last site reaches the apex, proving strong connectivity.

The first central board has outgoing masks on \(0,\dots,8\) equal to \((470,508,504,497,480,449,384,256,0)\). The mask of sites **beating** the apex is 407. Use 9 as its local name. Reverse these eight comparisons to get the second board:
\[
 (1,9),(1,3),(3,4),(3,7),(4,7),(5,8),(6,9),(8,9).
\]
Four of the \(9!\) identifications of the two central boards fixing the apex attain distance eight and none uses fewer. This minimality is for these two central boards under that marking.

## Absolute heights and the binary error

For an integer \(z\ge0\) define \(f(0)=0\), \(f(2u+1)=f(u)\), \(f(2u)=f(u)+u+[u\text{ odd}]\). Give the left block the digits of \(x\) and the right block the reverse complement of the digits of \(y\). For even positive \(x,y\), the exact two-flank formula is
\[
 H=K+Zxy+(B-h)x+(C-h)y+h(f(x)+f(y)).
\]
Here \(K=H(D+v)\), \(h=H(D)\), and \(Z=\sum_{S\subseteq D}H(S)H(D-S)\), with empty count one. For \(B-h\), count paths on each nonempty subset ending at a site beating \(v\), weighted by the complementary path count. For \(C-h\), count paths starting at a site beaten by \(v\) with the same weighting. [Prior two-flank identity](../chanpak_gap_star_ports_20261122/README.md)

| Central board | \(K\) | \(h\) | \(B\) | \(C\) | \(Z\) |
|---|---:|---:|---:|---:|---:|
| First | 507 | 19 | 1,698 | 591 | 2,048 |
| Second | 3,549 | 625 | 7,620 | 6,270 | 14,336 |

Set \(y=2x\) and \(\delta(x)=x-f(x)\). For even \(x\), this gives
\[
 H=K+2Zx^2+(B+2C)x-2h\delta(x).
\]
The coefficients \((K,B+2C,2Z)=(507,2880,4096)\) on the first board are those of \(A(64x+23)\). On the second board they are seven times as large. Its individual left and right coefficients have different ratios; this explains the prescribed doubling of the right address. For **every even** \(x\ge2\), the two readings are
\[
 H_1=A(64x+23)-38\delta(x),\qquad
 H_7=7A(64x+23)-1250\delta(x).
\]
Therefore \(7H_1-H_7=984\delta(x)\) and \(625H_1-19H_7=492 A(64x+23)\): one can recover the intended value and its error from two ordinary path counts.

For binary one positions \(I\), counted from the low end,
\[
 \delta(x)=[x\text{ odd}]+\sum_{i<j\in I}(2^{j-i-1}+[j-i=1]).
\]
Each higher one contributes its full power of two to the inversion sum if all lower bits are zero. Subtracting the occupied lower positions gives the formula. Thus \(\delta(x)=0\) for even positive \(x\) exactly at powers of two. This proves the infinite family and its failure boundary for these particular boards. [Pair-distance formula](../chanpak_e61_fibonacci_target_20261122/REFLECTED-SUFFIX.md)

A two-site example explains the search. Take two forward central sites, with the second alone beating the apex. Its table is \((K,h,B,C,Z)=(3,1,3,3,4)\). At equal even addresses its count is \(A(2x+2)-2\delta(x)\). For the doubled-address construction, search larger cores with \(2Z=s^2, B+2C=s(2b-1), K=A(b)\), and for another core with all three right-hand sides multiplied by seven. Both tests succeed at \((s,b)=(64,23)\).

## The prime values

**FINITE-EXACT.** Among \(1\le k\le300\) the prime lower values occur precisely at exponents \(1,2,8,10,11,13,16,28,43,71,110,118,166,178\). The PARI/GP command is `select(k->isprime((64*2^k+23)*(64*2^k+22)+1),[1..300])`. Infinite primality on this subsequence remains open. Its indices alternate between 0 and 1 modulo 3, so all these heights are 1 modulo 3. More generally every prime value of \(A\) greater than three is 1 modulo 3. Thus both \(p+2\) and \(7p+2\) are divisible by three for these primes.

**PROVED.** Infinitely many primes divide these lower heights, each 1 modulo 6. If an odd prime \(p\ne3\) divides \(A(n)\), then \(-n\) is a nontrivial cube root of unity modulo \(p\). If only finitely many primes divided the lower heights, fix any one exponent. By the periodicity of 2 modulo suitable powers of each prime in that finite list, every valuation at this exponent can be preserved along arbitrarily large exponents. The growing heights would then have constant factorization. This divisor statement allows no inference that an individual divisor is a tournament path count.

## A bound on any finite bank with synchronized addresses

**PROVED.** Fix a finite collection of central tournaments and their apex orientations. In each, fix nonnegative integers \(i,j\) and give the flanks the addresses \(2^ix,2^jx\). Given positive integers \(e,s\) and any fixed integer \(b\), such a collection realizes the prescribed \(eA(sx+b)\) on only \(O((1+\log X)^2)\) even inputs \(2\le x\le X\). The restriction to two synchronized addresses is essential to the statement.

Indeed \(f(2^i x)=2^i x-\delta(x)\), so the count is exactly
\[
 K+2^{i+j}Zx^2+(2^iB+2^jC)x-2h\delta(x).
\]
Since \(0\le\delta(x)\le x\), a mismatch in the quadratic coefficient leaves finitely many inputs. Otherwise the equation reduces to \(f(x)=c x+d\) for fixed rationals \(c,d\), as \(h>0\).

Let \(\phi(x)=\sum_{j\ge0}\operatorname{bit}_j(x)2^{-j-1}\) be the base-two radical inverse. For \(G(x)=f(x)-x(1-\phi(x))\), the binary recurrence gives exactly
\[
 G(2u)=G(u)+[u\text{ odd}],\qquad G(2u+1)=G(u)-(1-\phi(u))/2.
\]
Hence \(|G(x)|\le m\) for \(x\) of bit length \(m\). The linear equation forces \(|\phi(x)-(1-c)|\le(m+|d|)/x\). For \(2^{m-1}\le x<2^m\) the values \(\phi(x)\) occupy distinct sites of a grid spaced by \(2^{-m}\). The required interval contains just \(O(m+|d|)\) sites. Sum over bit lengths and then over the fixed bank. This specifies a quantitative obstruction to using finitely many synchronized recursion rules for all A002061 targets. [Earlier radical-inverse transfer](../chanpak_absolute_window_reanchoring_20261114/LINEAR_WINDOWS.md)

Run `python3 -B paired_check.py --distance`. The [verifier](paired_check.py) computes the coefficients, builds the adjacency matrices and independently counts full paths by cutting at the apex. With `--exponent 10` it also prints the two 33-site matrices in outgoing-mask form.
