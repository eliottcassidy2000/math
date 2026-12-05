# Zero, the sign skeleton, and the dyadic quadratic gates

The predecessor of the dyadic-size ladder \(2,4,8\) can mean either 1 (previous positive power of two) or 0 (the extra absorbing state). It cannot be a doubling step from zero. In the Fano indexing of the octonions, the all-zero *label* refers to \(e_0=1\), not to the zero octonion; the eight labels index basis vectors, there is in addition a zero vector in the algebra. The real division-algebra sizes are \(1,2,4,8\). See [Baez](https://arxiv.org/abs/math/0105155).

Call \(\{-1,0,1\}\) the **sign skeleton**: every integer is placed in it by the multiplicative sign map, and its three entries are exactly the solutions of \(z^3=z\) in \(\mathbb Z\). Neither sign unit is prime, and zero is not a prime element. Yet \((0)\) is a prime ideal in \(\mathbb Z\), and \(\{0\}\) is a prime ideal of the pointed multiplicative monoid since its complement is closed. In a pointed-monoid model of the [field with one element](https://arxiv.org/abs/1005.0287), the unsigned boundary is \(\{0,1\}\); signs add a second unit, not a second prime. Compare the [earlier zero-state tournament near-join](https://github.com/eliottcassidy2000/math/commit/88516f8b3534b62e5deee21572295d05544ac2b2), which likewise distinguishes a zero in the coding from a source of new independent moves.

## All integer cycles and an exact parameter switch

For \(f_c(z)=z^2+c\), distinct adjacent points in a cycle have integer difference satisfying \(z_{i+2}-z_{i+1}=(z_{i+1}-z_i)(z_{i+1}+z_i)\). No factor vanishes on a nontrivial cycle, so every absolute difference is the same. At its maximum the two cyclic neighbors therefore coincide. This excludes periods greater than two.

The [earlier integer-feeder classification](https://github.com/eliottcassidy2000/math/commit/af85a77dab66f3252f42291ca722d0fba4fd4b7f) admits the following coupled form. For each \(k\ge0\), at \(c=-k(k+1)\) there are the fixed points \(-k,k+1\), and at \(c=-k(k+1)-1\) there is the two-cycle \(k\leftrightarrow-k-1\); there are no other parameters with cycles. Fixed points solve \(c=z-z^2\); distinct cycle points have sum \(-1\), by subtracting their two equations. In the quotient by sign, on the two addresses \(k,k+1\) the first parameter acts by identity and the second by transposition. This exact one-unit parameter switch does not move either address, but it does change the signed representatives.

In fact compare the full integer bounded-orbit sets. The period-two parameter has exactly the signed addresses \(\{\pm k,\pm(k+1)\}\), with depth at most one: a new predecessor of a sign partner would require a square \(k^2+1\) or \((k+1)^2+1\), impossible except for the zero degeneracy that is already counted. The fixed parameter has the same signed addresses, plus 0 only when \(k=1\); new predecessors of the sign partners require \(k^2-1\) or \((k+1)^2-1\) to be nonnegative squares, hence the relevant positive magnitude is 1. At \(k=0\) zero is already included. For an integer orbit, bounded means eventually periodic; unbounded implies eventual escape since \(z^2+c>|z|\) once \(|z|\) is large. The complete marked chart is:
- \(c=0\): 0 fixed, and both signs of 1 feed 1.
- \(c=-1\): \(0\leftrightarrow-1\), and 1 feeds 0.
- \(c=-2\): \(0\to-2\to2\) fixed, and both signs of 1 feed \(-1\).
- \(c=-3\): \(0\to-3\to6\to\cdots\) escapes; both signs of 1 arrive at \(-2\) on \(1\leftrightarrow-2\).
- All other integer \(c\): every point of the sign skeleton escapes.

Zero is the unique unpaired input under \(z\mapsto-z\). In every member of the family \(f_c^{-1}(c)=\{0\}\); every other nonempty integer fiber has two inputs. This offers a testable meaning for “primitive” independent of integer primality: zero is the unique singleton-fiber input, or critical point.

## Dyadic diagonal and the exact failure of mod 2

Take the midpoint \(m\) as the size of a *negative* parameter, \(c=-m\). Then the extended rail \(m=0,2,4,8,\ldots\) has fixed-point dynamics at 0 and 2, and **every integer orbit escapes** at 4, 8 and every later power of two. A power of two greater than one equals \(k(k+1)\) only for \(k=1\), and never equals the odd \(k(k+1)+1\). Restoring the omitted positive rung 1 gives the unique dyadic two-cycle parameter, \(c=-1\). More broadly, a two-cycle parameter below \(-1\) cannot have negative magnitude a square, since \(k^2<k^2+k+1<(k+1)^2\) for \(k\ge1\). For a prime \(p\mid k^2+k+1\) other than 3, the class of \(k\) has order exactly 3 and \(p\equiv1\bmod3\). At 3, the factor occurs exactly once when \(k\equiv1\bmod3\), by writing \(k=1+3u\).

Modulo 2 the map reduces to \(z\mapsto z+c\): even \(c\) always looks fixed and odd \(c\) always looks period two. The dyadic escape rail shows exactly why that parity picture cannot certify integer cycles. This is the same separation of residue restrictions and absolute target conditions used in the [dyadic twin sieve](https://github.com/eliottcassidy2000/math/commit/7a35dee6c01f8db6c2c417d0c79fa2727ec75947), not an equivalence of the dynamics.
