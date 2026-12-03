# Three axis pictures, and a local test for changing shape without changing dimension

The analogy becomes useful once the axes are separated. The degree-two Moore line really changes **diameter**; the fixed diameter-two line changes **degree**. The two Chan–Pak lines are a **multiplicative** generator reduction. Pollock moves on an **additive** number-of-summands axis. Figurate numbers supply a way to hold dimension fixed and change shape, which leads to a sharp modular result.

## 1. Moore and Chan–Pak

For degree two and diameter \(D\), the Moore bound is \(1+2D\), and the odd cycle \(C_{2D+1}\) attains it. At fixed diameter two, the degree possibilities are \(2,3,7,57\); degree 57 is still undecided. The odd-degree spectral gap \(t=\sqrt{4d-3}\) separates the last three candidates as \(3,5,15\). The trace condition forces \(t\mid15\), while \(d=2\) is the odd-cycle arm's intersection with this diameter slice. The order \(2D+1\) should not be treated as an arbitrary odd count at a fixed radius. See [Hoffman and Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) and our [earlier triangle calculation](../chanpak_square_rail_moore_nested_quotients_20261203/).

For Chan–Pak, ordered joins multiply Hamiltonian path counts. With the exact witnesses at 49, 63 and 343 checked in [audit.js](audit.js), the converse reduction is explicit: it suffices to realize **\(p\)** for odd primes \(p\ne7\), and **\(7p\)** for odd primes \(p\ne3,7\). Write an odd target as \(7^a m\) with \(7\nmid m\). If \(a=0\), use prime factors. If \(a\ge2\), every such \(a\) is a nonnegative combination of 2 and 3, so use 49 and 343 along with prime factors. If \(a=1\), use a sevenfold prime factor if \(m\) has a prime other than 3, or else use \(63=7\cdot3^2\) when \(m\) has at least two factors of 3. The exceptional cases left are 7 and 21. These are two generator lines, not two geometric coordinates of each tournament. Nothing here assumes all primes on them have witnesses.

## 2. Figurate axes that meet, and a new interpolating family

The simplex and polygonal families intersect at triangular numbers:
\[
 S_d(n)=\binom{n+d-1}{d},\qquad
 P_s(n)=n+(s-2)\binom n2,\qquad S_2(n)=P_3(n).
\]
Here \(n\) is scale, \(d\) is dimension, and \(s\) is the number of polygon sides. Increasing simplex dimension performs a discrete summation, while increasing the number of sides adds a fixed quadratic sequence. For \(n\ge1\), using powers \(z^{n-1}\), their generating functions are \(1/(1-z)^{d+1}\) and \((1+(s-3)z)/(1-z)^3\), respectively. The former changes its pole order across the dimension axis; the latter changes only its numerator at fixed pole order three.

Interpolate **at fixed dimension** by allowing \(s\) of the \(d\) coordinates to have either sign. Put
\[
 R_{d,s}(n)=\#\left\{x\in\mathbb Z^d:
      \sum_i|x_i|\le n-1,\quad x_{s+1},\ldots,x_d\ge0\right\}.
\]
Each signed coordinate contributes \((1+z)/(1-z)\) rather than \(1/(1-z)\), and the nonnegative slack gives one more geometric series. Thus the \(z^{n-1}\)-series is \((1+z)^s/(1-z)^{d+1}\). The \(s=0\) endpoint is the simplex and \(s=d\) is the cross-polytope. For \(d=3,s=2\), this gives exactly the octahedral numbers \(O(n)=(2n^3+n)/3\): summing the planar diamond counts \(2j(j+1)+1\) for \(0\le j<n\) gives that cubic. It is the same sequence as the usual octahedral pile even though the displayed lattice domain has a different shape. Along this sign-choice axis the growth degree stays \(d\), but the residues can change abruptly.

## 3. A prime-power test at dimension 57

Take \(d=p-2\) for an odd prime \(p\ge5\). The reduction modulo \(p\) of the interpolation series is
\[
 \frac{(1-z)(1+z)^s}{1-z^p}.
\]
For \(1\le n\le p\), the residue value is the coefficient of \(z^{n-1}\) in the numerator. This matches the polynomial in \(n\) over \(\mathbb Z_p\) because
\[
 R_{d,s}(n)=\sum_{i=0}^s\binom{s}{i}\binom{n-i+d-1}{d}
\]
for all positive \(n\), with the usual polynomial binomial and no denominator divisible by \(p\). In particular the \(n=p\) coefficient represents \(n=0\bmod p\), not a convention assigning value zero to the full signed polynomial at zero.

* At \(s=0,1,2\) the value set is exactly \(\{0,\pm1\}\). The simplex needs \((p-1)/2\) summands to cover \(\mathbb F_p\).
* At \(s=p-3\), the value at \(n=1,\dots,p\) is \((-1)^{n-1}n^2\). The two representatives \(n,p-n\) have opposite parity, so the image consists of squares and their negatives, plus zero. In particular it is all of \(\mathbb F_p\) when \(p\equiv3\bmod4\).
* At \(s=p-2\), the value is \((-1)^{n-1}(2n-1)\) for the same representatives. This is a permutation for every odd \(p\): a collision across the signs would require \(n+n'=p+1\), which would put both indices at the same parity.

For \(p=59\) (dimension 57) the budget can be computed exactly for **every** \(s\) and **every** power of 59. Compute the image \(I\) and its subset \(G\) of residues having at least one preimage of nonzero derivative. For a polynomial of degree less than \(p\), its derivative at \(a\) is \(\sum_{b\ne a}f(b)/(a-b)\), from the Lagrange basis \(1-(x-b)^{p-1}\). The replay simultaneously computes the least \(j\) with \(jI=\mathbb F_{59}\) and the least \(j\) with \(G+(j-1)I=\mathbb F_{59}\). These agree for every shape. The first is a lower bound at modulus 59; the second gives an upper bound at every power, since Hensel lifts the regular entry while the other entries are fixed. The indices can all be made positive by adding multiples of the modulus. The set \(I\) contains zero in each of the 58 cases, so the lower bound holds for "at most \(j\)" as well.

| signs allowed \(s\) | minimum budget modulo every \(59^e\), \(e\ge1\) |
|---|---:|
| 0–2 | 29 |
| 3 | 15 |
| 4 | 10 |
| 5 | 6 |
| 6 | 5 |
| 7 | 4 |
| 8–15, 22–23 | 3 |
| 16–21, 24–55 | 2 |
| 56–57 | 1 |

Thus the same dimension that locally forces 29 simplex summands permits one term at the far end of the shape axis. It is **not** even monotone in the middle: the budget rises from two to three when the 22nd sign is added. At the last two shapes every residue has a regular preimage, so the shapes are surjective at all powers, not just at 59. This is local arithmetic only.

## 4. Ordinary octahedral Pollock has no fixed congruence obstruction above two

For every positive modulus \(m\), **two positive octahedral numbers hit every residue modulo \(m\)**. One suffices for every residue exactly when \(m\) has no prime factors other than 2 and 3.

At 2, \(3(O(x)-O(y))=(x-y)(1+2(x^2+xy+y^2))\) has an odd second factor, proving permutation modulo every power of two. At 3, restrict to any fixed index class modulo 3. For \(x=a+3u,\ y=a+3v\) the second factor is a unit modulo 3, so \(O(a+3u)\) is a permutation modulo \(3^e\) as \(u\) ranges modulo \(3^e\).

For \(p\ge5\), scale by 3 and put \(f(x)=2x^3+x\). The collision conic \(2(x^2+xy+y^2)=-1\) has \(p-\chi_p(-3)\) points by completing the square and the two-dimensional quadratic character sum. Its off-diagonal points count ordered distinct preimages with the same value. Its diagonal points are exactly the critical arguments. Every critical value has a simple preimage as well: a critical root is double, never triple, in the fibre cubic, and its other root is rational and simple. Thus a fibre of distinct-size two corresponds to one diagonal point. If \(u_2,u_3\) count fibres of sizes two and three, the conic count is \(3u_2+6u_3\). Therefore the image size is exactly
\[
 p-u_2-2u_3=\frac{2p+\chi_p(-3)}3>p/2.
\]
Two translates of this image must intersect in \(\mathbb F_p\); hence any target is a sum of two values, with regular preimages available. Lift one argument to every power by Hensel. Combine the arguments across prime powers by the Chinese remainder theorem, taking moduli \(2^e\), \(3^{e+1}\) and \(p^e\) on the indices as appropriate, then shift to positive indices. The same image formula is strictly less than \(p\) for \(p\ge5\), proving the one-term obstruction there.

This separates Pollock's two axes cleanly. For actual **heights**, the six-term exceptions in the verified range are real, and the [current seven-term tail](../pollock_quaternion_rotation_cutoff_20261203/) still leaves a finite gap. For **residues**, the obstruction is already gone after two terms. A proof must therefore control the sizes of the chosen summands (as Brady's [scale-and-positivity construction](https://arxiv.org/abs/1509.04316) does), not just solve more congruences. The 57-dimensional experiment shows what can be gained by changing shape, and exactly what that gain does not prove.
