# Nine coefficients govern every universal smooth cubic triple

Euler's five-label Petersen classification gives six universal supports at best. For arbitrary size the extremum does not grow cubically or even quadratically: it is exactly \(2N+4\) for \(N\ge9\). A universal support means three distinct coefficients from the board such that their diagonal cubic form is onto \(\mathbb Z_p\) at every prime; the same form stays fixed. All coefficients here are distinct positive \(2,3\)-smooth integers, as in the [Petersen board](https://github.com/eliottcassidy2000/math/commit/fbdc79bb5a32c6ffe289e41a08d2d6b1e4f5d77d).

## The core and exact extension law

Set \(C=\{1,2,4,3,6,12,9,18,36\}=\{2^b3^a:0\le a,b\le2\}\). Let \(B\) be an arbitrary board, \(S=B\cap C\), and \(m_a=\#\{c\in B\setminus S:v_3(c)=a\}\). Write \([i,j]\) for the indicator that both labels \(i,j\) belong to \(S\). The universal-support count is exactly
\[
  U(B)=U(S)+m_0([1,3]+[3,9])+m_1[1,9]+m_2[1,3].
\]

Indeed every good triple has \(v_3\)-pattern 012, 001, or 000 (the last with exactly two unit classes equal up to sign mod 9). So a label with \(v_3\ge3\) never participates. Every remaining noncore label has \(v_2\ge3\), so its two partners must both be odd: the other allowed \(v_2\)-patterns 011 and 012 contain no high valuation. Those odd partners, having \(v_3\le2\), are precisely among \(\{1,3,9\}\); in particular a good triple contains *at most one* noncore label. Applying the \(v_3\) test to those pairs gives the formula. Away from 2 and 3 the inputs have unit coefficients. At nonsplit primes cubing permutes the field; at split \(p\ge13\) the binary cubic already handles unit targets. To reach zero with a nonzero regular ternary vector, the smooth diagonal projective cubic has a point by Hasse, and that point gives a nonzero vector with nonzero gradient. For unit targets at \(p=7\), each rail takes values \(0,\pm a_i\); three identical sign classes cover \(0,\pm a,\pm2a,\pm3a\), two identical classes plus another cover all by Cauchy–Davenport, and three distinct classes already cover all by singletons. Regular solutions lift.

## Extremum and all large maximizers

For core subset size \(s=0,\dots,9\), the maxima of \(U(S)\) are
\[
  0,0,0,1,3,6,11,15,19,22 .
\]
The finite ledger below uses the two local tests on only nine labels. These entries are also the full board maxima for \(N\le9\): for each \(s\le N\), add at most \(2(N-s)\) for outsiders. This bound alone settles \(5\le N\le9\) for \(s\ge3\); for \(s\le2\) at most one outside completion per outsider is possible, and for \(s<2\) none. The same bounds give \(N\le4\) directly. For \(N\ge9\), compare \(U(S)-2s\) in the ledger: its unique largest value is 4 at \(s=9\). Equality then requires each outsider to attain degree two, equivalently \(a=0\). Thus **every** large extremizer is the complete nine-label core plus distinct pure powers of 2 of exponent at least 3.

At the other extreme, a single added label, no matter how large, can close at most two triples. The exact noncore extension is carried by the length-two path \(1-3-9\) or a single edge on that path's three vertices. It is the same incidence data that makes the support count linear.

## Reproduce the finite ledger

~~~python
from itertools import combinations
C = [(a,b) for a in range(3) for b in range(3)]

def good(T):
    a = sorted(a for a,b in T)
    b = sorted(b for a,b in T)
    at2 = b[1] == 0 or b in ([0,1,1], [0,1,2])
    at3 = a in ([0,0,1], [0,1,2]) or (
           a == [0,0,0] and len({b % 3 for _,b in T}) == 2)
    return at2 and at3

assert [max(sum(good(T) for T in combinations(S,3))
            for S in combinations(C,k)) for k in range(10)] == [
                0,0,0,1,3,6,11,15,19,22]
~~~
