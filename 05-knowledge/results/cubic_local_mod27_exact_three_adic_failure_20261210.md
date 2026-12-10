# The sharp cubic local test at 3 and its exact failure density

2026-12-10. In [Gauss's rare-failure expansion](https://github.com/eliottcassidy2000/math/commit/f91727c928551d6aad4add7904d5f3968f841849), the finite test at 3 used modulus 81 and the first nontrivial 3-adic term was bounded by \(O(n^6 9^{-n})\). The exact test needs only modulus 27. Counting its remaining small sign boards gives the entire 3-adic factor, and extends the global expansion past the \(9^{-n}\) scale.

## Why 27 suffices, and why 9 does not

Suppose \(F=\sum a_i X_i^3\) is onto modulo 27. In particular some coefficient is a unit. For a target \(t\in\mathbb Z_3\) of valuation \(v\in\{0,1,2\}\) take a solution modulo 27. Since \(3^3\nmid t\), some unit input has coefficient valuation \(d\le2\). The cube of a unit can attain every value in its fixed coset modulo 9: in the lift from \(3^k\) to \(3^{k+1}\) with \(k\ge2\), adding \(j\,3^{k-1}\) to a unit input changes its cube by \(j\,3^k\) times a unit modulo \(3^{k+1}\). A coefficient of valuation \(d\) therefore allows correction from precision \(3^{d+2}\) onward, by varying just that input.

For \(d\le1\), the given solution already has that precision. Otherwise assume no unit input has coefficient valuation 0 or 1. Take a coefficient \(a_i\) of valuation 0, whose input is then divisible by 3. Replacing this input by \(3u\) does not affect the output modulo 27 but tunes the next digit freely: \(27a_i u^3\bmod81\) visits all three multiples of 27. Now vary the unit input on a valuation-two rail to lift from modulus 81 to the exact target. Higher valuations reduce to the three tested shells by scaling all inputs by a common power of 3, and zero is represented. Necessity is immediate. The bound is sharp: \(X^3+3Y^3\) covers all residues modulo 9, but an output divisible by 9 forces both inputs divisible by 3, so it cannot represent 9 modulo 27.

## Exact local count

Let \(u,v\) count coefficients of valuation zero and one. Their sign classes have representatives \(1,2,4\) modulo 9 (after division by 3 for valuation one). These are the only distinctions relevant to the sumset mod 27, since the unit cubes mod 27 fill the two cosets \(\pm1\bmod9\). Coefficients of valuation two contribute either the zero set when there is no such coefficient, or the full subgroup \(\{0,9,18\}\) when at least one is present. Higher rails do not affect the test.

If \(u=0\) the board fails. If \(u\ge4\), or if \(u\ge1,v\ge4\), it passes: the minimal boards of those two forms pass by the finite sumset check below, and extra rails cannot destroy a pass. The only pairs with any failures among \(1\le u\le3,\ 0\le v\le3\) are:
 
| \((u,v)\) | Bad sign boards with a valuation-two rail | Bad sign boards without one |
| --- | ---: | ---: |
| \((1,0)\) | 3 | 3 |
| \((1,1)\) | 0 | 9 |
| \((1,2)\) | 0 | 27 |
| \((1,3)\) | 0 | 9 |
| \((2,0)\) | 9 | 9 |
| \((3,0)\) | 3 | 9 |

A fixed ordered sign assignment has per-rail probabilities \(2/9\) and \(2/27\) on the first two levels. The remaining \(s=n-u-v\) coefficients are all of valuation at least two with probability \(9^{-s}\); requiring no valuation-two rail replaces this by \(27^{-s}\). Multiply by \(\binom nu\binom{n-u}{v}\) and sum, assigning impossible pairs zero. The exact failure probability is
\[
\begin{split}
\delta_{3,n}={}&3^{-n}
 +(6n+36\binom n2+24\binom n3)9^{-n}\\
 &+\left(108n(n-1)+648n\binom{n-1}{2}
          +432n\binom{n-1}{3}+1296\binom n3\right)27^{-n}.
\end{split}
\]
For example the failing counts among \(27^n\) residue boards for \(n=1,\dots,6\) are \(27,729,8667,49761,255339,1395225\). These were also checked by dynamic programming on the reachable residue subsets, convolving each state with all 27 coefficient residues.

## Effect on the global expansion

Using the same Euler product and prime-wise bounds as Gauss, the expansion through scale \(10^{-n}\) is
\[
\begin{split}
1-\kappa_n={}&2^{-n}+3^{-n}+2n\,4^{-n}+5^{-n}-6^{-n}
 +(6n^2+1)7^{-n}+8n(n-1)8^{-n}\\
 &+(6n+36\binom n2+24\binom n3)9^{-n}-10^{-n}
 +O(n^2 11^{-n}).
\end{split}
\]
The new product interaction is the leading \(2^{-n}5^{-n}\), with a minus sign. The next possible interaction has base at least 12, and the prime tail for \(p\ge11\) has the stated bound. This is a local-density result, not a claim about integer representation.

## Finite check (Python 3)

~~~python
from itertools import product

C = {x**3 % 27 for x in range(27)}
signs = (1, 2, 4)

def onto(a):
    s = {0}
    for b in a:
        s = {(t+b*c) % 27 for t in s for c in C}
    return len(s) == 27

assert all(onto(a) for a in product(signs, repeat=4))
assert all(onto([a, *(3*b for b in bs)])
           for a in signs for bs in product(signs, repeat=4))

for u in range(1, 4):
    for v in range(4):
        bad_with = bad_without = 0
        for a in product(signs, repeat=u):
            for b in product(signs, repeat=v):
                board = [*a, *(3*t for t in b)]
                bad_with += not onto([*board, 9])
                bad_without += not onto(board)
        if bad_with or bad_without:
            print(u, v, bad_with, bad_without)
~~~
