# A Rigidity Theorem for the Fixed Gaussian Leg

This strengthens the fixed-leg paragraph in [the torus proof](README.md). It is a precise instance of “only the first few elements of the leg,” not a bound on all moving Fermat factors.

Fix a positive even Gaussian leg \(b\ge2\). Set \(D=b^2-1\). Suppose the Lucas multiplier \(k\) is an **odd squarefree divisor of \(D\)**. For a possible prime \(p=1+k2^{n+2}=a^2+b^2\),
\[
a^2+D=k2^{n+2},\qquad k\mid a^2\ \Rightarrow\ k\mid a .
\]
Putting \(a=ku\) gives the exact equation \(k u^2+D/k=2^{n+2}\). By [Maohua Le, Acta Arithmetica 64 (1993), Theorem 1 and Introduction](https://matwbn.icm.edu.pl/ksiazki/aa/aa64/aa6414.pdf#page=8), there are at most **two** positive index–parameter pairs except for the stated \((3,5)\) case. The endpoint cases \(k=1\) or \(D/k=1\) use the bounds summarized in that introduction: the exceptional constant 7 cannot equal \(b^2-1\). The \((3,5)\) case requires \(b=4,k=3\), and has exactly three solutions. These are bounds on candidates **before** imposing the required discrete order of 2.

For the first even leg \(b=4\), this entire slice can be exhausted:

| \(k\mid 15\) | \((u,n)\) solving \(ku^2+15/k=2^{n+2}\) | Values of \(p\) |
|---|---|---|
| 1 | \((1,2),(7,4)\) | 17, 65 |
| 3 | \((1,1),(3,3),(13,7)\) | 25, 97, 1537 |
| 5 | \((1,1),(5,5)\) | 41, 641 |
| 15 | \((1,2)\) | 241 |

The rows attain Le's bounds by substitution; the \(k=5\) case is his Assertion 1. The first row can also be solved by factoring \(2^{n+2}-a^2=15\), since reduction mod 3 makes \(n\) even. After screening primality, actual Fermat divisibility, and being **proper**, exactly one candidate remains: 641 at \(F_5\). The 17 in the first row is the whole \(F_2\), not a split. The 97 is not a divisor of \(F_3=257\); the 41 and 241 are larger than the respective rungs. Thus **every** one of the four squarefree-divisor lanes at \(b=4\), not just Euler's lane, is accounted for without a cutoff on \(n\). Other multipliers \(k\nmid b^2-1\) or moving legs do not have this bound.
