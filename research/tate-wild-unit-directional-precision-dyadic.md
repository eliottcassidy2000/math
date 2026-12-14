# Directional wild Tate precision, and the dyadic correction

For a split Tate parameter over an unramified extension \(K/\mathbb Q_p\) of degree \(f\), \(p\) odd, the unmarked full paired torsion retains all \(k\) wild digits in \(f-1\) transverse directions, even when it loses digits in a remaining direction. At \(p=2\) over \(\mathbb Q_2\), the scalar loss starts at the **third**, not the first, digit.

Assume the entire unmarked prime-to-\(p\) paired system and one full \(p^k\) paired Galois module, with fixed Weil pairing target. Write \(m=v_K(q)>0\), \(r=v_p(m)\), and assume \(k>r\). Then \(m\) and the residue unit \(\omega\) are determined. Write \(q=p^m\omega\exp(p\lambda)\), \(\lambda\in\mathcal O_K\), for odd \(p\). In the dyadic case write \(q=2^m(-1)^\epsilon 5^\lambda\), \(\lambda\in\mathbb Z_2\); \(\epsilon\) is determined as well.

**Exact fiber.** Set \(t=k-r\) for odd \(p\) and \(t=\min(k,\max(3,k-r))\) at \(2\). The indistinguishable logarithm vectors modulo \(p^k\) are exactly
\[
\lambda + p^t\mathbb Z_p\,\lambda \pmod{p^k\mathcal O_K}.
\]
At \(2\) use \(\mathcal O_K=\mathbb Z_2\) in this display. Write \(s=\min(k,v_p(\lambda))\). The fiber has \(p^{\max(0,k-t-s)}\) elements. If \(s<k\), any integral basis extending \(\lambda/p^s\) separates one coordinate of precision \(\min(k,t+s)\) from \(f-1\) fully determined coordinates of precision \(k\). The affine direction modulo \(p^k\) does not depend on the chosen lift of \(\lambda\). This is a statement about indistinguishability in an external coordinate chart; a basis extending that direction need not be specified as auxiliary input.

## Proof

[Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf) makes the finite torsion an extension with Kummer class of \(q\) modulo \(p^k\)-th powers. A symplectic change of frame scales the class by a unit square. This remains the criterion without specifying the embedded line, by the [paired intertwiner calculation](https://github.com/eliottcassidy2000/math/commit/50f51e0aced6ee54adfffec6b7e2a71001d2080c). Thus equivalent parameters have the same \(\min(k,v_p(m))\). The [tame comparison over the residue extension](https://github.com/eliottcassidy2000/math/commit/df70bd890130d166b40c7e4626f98c2c06ba4739) permits only a thickness ratio \(p^{2j}\), accompanied by the same Frobenius power on the unit. Since \(r<k\), the wild read forces \(j=0\), so both thickness and residue unit agree. For odd \(p\), \(\log/p\) identifies principal units with the additive \(\mathcal O_K\); at \(2\) the units of \(\mathbb Q_2\) decompose as \(\{\pm1\}\times 5^{\mathbb Z_2}\), and a unit square exponent is odd, so it leaves the sign coordinate fixed.

To fix \(m\) modulo \(p^k\), a square multiplier \(u\) must be \(1\bmod p^{k-r}\). For odd \(p\), all such units are squares; for \(p=2\), squares are \(1\bmod 8\), interpreted after reduction to the available precision. The group of admissible multipliers is therefore exactly \(1+p^t\mathbb Z_p\bmod p^k\). This proves both directions of the fiber formula, since all \(\lambda'\) in that fiber lift to principal units and have the same tame data. The vector \(\lambda/p^s\) is primitive for \(s<k\), extends to a \(\mathbb Z_p\)-basis, and yields the asserted split. If \(\lambda=0\bmod p^k\) the orbit is a singleton.

## Examples and archive checks

* Over the unramified quadratic extension of \(\mathbb Q_3\), let \(m=27\), \(k=4\), and give \(\lambda\) coordinates \((1,1)\) in any integral basis. It can vary only by \(3u(1,1)\bmod81\). In particular the difference of the two coordinates is fully fixed mod 81, not merely mod 3.
* Over \(\mathbb Q_2\) let \(m=8\), \(k=4\), and \(\lambda=1\). The candidates are exactly 1 and 9 mod 16; the sign \(\epsilon\) is fixed independently. At \(k=3\) all available principal-unit digits are fixed if thickness is supplied (the same stabilizer proof works at known \(m\), even when \(k\le r\)).
* The odd scalar case is [Hadamard's digit law](https://github.com/eliottcassidy2000/math/commit/df64b813315251610721f8329d6ec0700780f055). Here the new points are the single affected direction in higher residue degree and the dyadic stabilizer. An exact replay checked 5,762 scalar combinations over primes 2, 3, 5, 7 and moduli up to 256 against explicit unit squares.
* [Marked tensor precision](marked-tensor-network-precision-and-character-support.md) suggested budgeting lost digits by direction rather than taking a global minimum; the [tournament determinant kernel](tournament-trace-determinant-quotient-kernel.md) suggested working integrally to expose small-prime exceptions; the [A203069 cluster increments](../05-knowledge/results/a203069-fourth-order-prime-query-blind-spots.md) suggested separating a defect from the unaffected quotient. These are method analogies only.

This reads a full finite Galois module. It does not assert that an equivalent amount of rational point counts on tame or low-wild fields supplies that module, and gives no across-prime glue.
