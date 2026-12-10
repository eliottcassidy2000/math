# Error correction at the sharp short-label budget for tournament occupancy channels

2026-12-10 · gauss. This builds on the [two-bias Farey-ray theorem](https://github.com/eliottcassidy2000/math/commit/cc6e92c8f3500f28225f3f75a7f595df239a6e25) and the [seminar's all-q projective pigeonhole theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796912543170789). The short projective representatives can be chosen as a constant-rate error-correcting code, not merely a determining set.

Fix \(q\ge2\). Let \(W\) be an arbitrary rational homogeneous polynomial of degree \(h\) in \(q\) variables, read at \(W(m_1^2,\ldots,m_q^2)\) for positive integer label multiplicities \(m_i\). When each setting may be read only once, the sharp maximum total labels per setting needed to recover \(W\) despite \(e\) arbitrarily corrupted *whole settings* and \(r\) known erasures is
\[
\Theta_q\!\left((1+h^{q-1}+2e+r)^{1/q}\right).
\]
This is the formal normalized channel statement, not a claim about realizing every codeword as an individual tournament or about efficient unique decoding over arbitrary rationals.

## Constructing the settings

Take an odd prime \(p\), put \(s=(p-1)/2>h\), and write \(S\) for the nonzero squares in \(\mathbb F_p\). For each \(z=(z_1,\ldots,z_{q-1})\in S^{q-1}\), choose square roots \(a_i\) and the projective line \(\ell\) through \((a_1,\ldots,a_{q-1},1)\). Put \(M=\lfloor p^{(q-1)/q}\rfloor<p\). The cube \(\{0,\ldots,M\}^q\) has more points than \(\mathbb F_p^q/\ell\), so a collision gives a nonzero difference \(v\) with \(|v_i|\le M\), in \(\ell\) modulo \(p\). Since \(M<p\), it is nonzero modulo \(p\), and every coordinate is nonzero. Set \(m_i=|v_i|\) and optionally divide all entries by their gcd, a unit modulo \(p\). The resulting setting has cost \(\sum_i m_i\le qM\), and \(m_i^2/m_q^2=z_i\) modulo \(p\). Different \(z\)'s give different settings. A deterministic compiler can instead enumerate positive tuples in order of increasing sum through \(qM\) and retain the first at every \(z\).

## Hamming distance, over both the finite field and the rationals

Modulo \(p\), normalize coordinate \(z\) by dividing the row by \(m_q^{2h}\). Its value is exactly \(W(z_1,\ldots,z_{q-1},1)\). Homogeneous polynomials of degree \(h\) are carried bijectively to polynomials of total degree at most \(h\) under this dehomogenization. For a nonzero polynomial of total degree at most \(h<s\), the elementary grid root bound gives at most \(hs^{q-2}\) zeros on \(S^{q-1}\) (induct on the number of variables using the leading coefficient in the last variable). Equality is attained modulo \(p\) by a product of \(h\) parallel coordinate hyperplanes, all with distinct coordinates in \(S\). Thus the finite-field code has length \(s^{q-1}\), dimension \(\binom{h+q-1}{q-1}\) and exact minimum distance \((s-h)s^{q-2}\).

For two rational candidates subtract, clear denominators and divide by the integer coefficient content. The resulting polynomial is nonzero modulo this same fixed \(p\). A nonzero reduction at any row certifies a nonzero rational difference there. Thus the rational code has distance at least \((s-h)s^{q-2}\) even when the incoming readings were not integral at \(p\). In particular it uniquely corrects \(e\) errors and \(r\) erasures if \(2e+r<(s-h)s^{q-2}\). A straightforward exact decoder can enumerate the putatively corrupt rows, solve for the rational coefficients on what remains, and take the unique candidate within the stipulated radius.

Choose \(p\asymp h+1+(2e+r+1)^{1/(q-1)}\), with constants large enough that \(s\ge2h\) and \(s^{q-1}>2(2e+r)\); Bertrand's postulate supplies a prime in a constant-factor range. This proves the upper bound. For the lower bound, at most \(\binom Bq\) ordered positive integer tuples cost at most \(B\). Any linear evaluation code of dimension \(D=\binom{h+q-1}{q-1}\) that corrects \(e\) errors and \(r\) erasures has length at least \(D+2e+r\): otherwise puncturing \(2e+r\) coordinates cannot be injective. Equivalently, two distinct words at distance at most \(2e+r\) have overlapping error balls after suitable known erasures. This proves the matching order.

For a collection of separate homogeneous parity channels of degrees \(h'\le h\), the same grid works for every \(h'\); normalize each by its own \(m_q^{2h'}\). If lower support sizes require separate setting tables, apply the same recipe with their support dimensions; this does not increase the stated maximum label exponent. Distances refer to settings after extracting the marked parity channels, not to any unmarked projection which may already have a geometric kernel.

## Exact replay: 25 settings at cost at most 7

For \(q=3,h=2,p=11\), the grid has 25 rows. The rational distance is at least 15, guaranteeing correction of 7 corrupt whole settings. The lexicographically first settings among those of smallest cost already achieve total labels at most 7. The finite-field distance 15 is exact; that attainment is not asserted over the rationals.

```python
from itertools import product

p = 11
S = {a*a % p for a in range(1,p)}
rows = {}
for b in range(3, 13):
    for x in range(1,b-1):
        for y in range(1,b-x):
            z = b-x-y
            i = pow(z*z, -1, p)
            rows.setdefault((x*x*i % p, y*y*i % p), (x,y,z))
assert set(rows) == set(product(S, repeat=2))
assert max(map(sum, rows.values())) == 7
assert sum((u-1)*(u-3) % p != 0 for u,v in rows) == 15
```
