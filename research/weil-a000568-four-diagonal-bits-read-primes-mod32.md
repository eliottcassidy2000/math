# Four A000568 bits recover prime addresses modulo 32

Follow the [single-bit Gilbreath/MRB bridge](https://github.com/eliottcassidy2000/math/blob/d7fd632b3c3eb80e164ee957caf68c80a7692570/research/weil-a000568-gilbreath-prime-rank-and-mrb-colour-rails.md). The full count, not merely an isolated cycle sector, supplies four exact bits on prime addresses.

**Theorem.** For every prime \(p\ge7\), write \(c=(p-1)/2\). Then the lowest four bits of the normalized full count satisfy
\[
 R_p=\frac{\mathrm{A000568}(2p)}{2^p}\equiv
     \frac{5c-6c^2-8c^3}{3}\pmod {16}.
\]
This is a permutation of \(c\bmod16\), so four bits recover \(p\bmod32\).

## Why the higher sectors vanish here

The valuation formula in the [first-bit proof](https://github.com/eliottcassidy2000/math/blob/d7fd632b3c3eb80e164ee957caf68c80a7692570/research/weil-a000568-gilbreath-prime-rank-and-mrb-colour-rails.md) gives at least four powers of two from every even cycle-count sector of size at least six, since \(c_{\rm cyc}(c_{\rm cyc}-2)/2-v_2(c_{\rm cyc}!)\ge4\) there. For the four-cycle sector, use [Euclid's arrival formula](https://github.com/eliottcassidy2000/math/blob/d7da35c98e42388ed07b1ef885d3fc1f9d61dd19/research/euclid-a000568-every-even-cycle-sector-first-two-bits.md): it begins at bit 3, and that bit is the first normalized bit at order \(2p-2\). That bit is zero because \(p-1\) is even and at least six, so it is neither 2 nor an odd prime power. The two-cycle partition \((p,p)\) contributes at valuation \(p-2\ge5\), and the remaining two-cycle partitions have lengths \((a,2p-a)\) for odd \(1\le a<p\). They have coprime distinct lengths. Thus
\[
 R_p \equiv \sum_{\substack{1\le a<p\\a\ {\rm odd}}}
                         \big(a(2p-a)\big)^{-1}\pmod {16}.
\]
The product \(z=a(2p-a)\) is 1 mod 4, so \(z^{-1}=2-z\bmod16\) because \(z(2-z)=1-(z-1)^2\). Sum over the first \(c\) odd integers; their sum is \(c^2\) and their squared sum is \(c(4c^2-1)/3\). This gives the displayed cubic. As a 2-adic polynomial it reduces to \(c\bmod4\), and replacing \(c\) by \(c+4\) adds 12 mod 16. Hence it permutes all 16 residues. Independent odd-partition enumeration verified the full Burnside sum mod 16 at the 12 primes from 7 through 47.

## Exact half-gap readout and its limitation

For primes \(q_j\ge7\), decode \(c_j\bmod16\) from \(R_{q_j}\). Then \(g_j=(q_{j+1}-q_j)/2\equiv c_{j+1}-c_j\bmod16\). With the comparison signs retained this determines the corresponding residues at every iterated absolute-difference row. Without the signs it does not determine the integer triangle, even if the first few left boundary values are supplied.

Exact consecutive-prime witnesses are
\[
\begin{array}{c|l|l}
\text{first prime}&g&\text{left entries through depth 5}\\
574723 &(2,3,4,24,5,1)&(2,1,0,19,1,3)\\
876643 &(2,3,4,8,21,1)&(2,1,0,3,3,1).
\end{array}
\]
Both have span 78, ordered prime residues \((3,7,13,21,5,15,17)\bmod32\), and the same first three left entries. Hence the entire six-half-gap address reads agree mod 16 and the four normalized tournament bits at every prime agree. The final interior apex is still 3 versus 1. Direct trial division of both length-79 intervals verifies consecutiveness.

## Sixteen independent model rails rather than two

In the [same linear MRB probe model](https://github.com/eliottcassidy2000/math/blob/d7fd632b3c3eb80e164ee957caf68c80a7692570/research/weil-a000568-gilbreath-prime-rank-and-mrb-colour-rails.md), label each prime by the four bits of the decoded \(c\bmod16\). Multiply the \(p^{-k}\) probe weights by any of the 16 Walsh characters of that label. For every fixed probe count, the joint Gaussian limit has 16 independent blocks with the same inverse-power Gram matrix: the [prime number theorem in arithmetic progressions](https://people.math.harvard.edu/~elkies/M229.26/index.html) at modulus 32 makes all 16 labels have equal limiting weighted mass, and character orthogonality kills the cross-covariances. The maximal number of orthogonal colour-only coefficient patterns is 16, the dimension of functions on the label set. This uses independent model signs, not independence of successive primes, and does not transfer to the nonlinear MRB constant without additional work.
