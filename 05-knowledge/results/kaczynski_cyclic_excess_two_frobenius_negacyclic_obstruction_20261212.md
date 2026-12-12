# Frobenius excludes the degree-nine cyclic chart one step above Moore

2026-12-12. [The even-clock parity obstruction](https://github.com/eliottcassidy2000/math/commit/c648fd66e08a0f5ccc8ad5acebac3ecf56a75f82) rules out the first excess in several degrees, but not degree nine. There is a separate finite-field obstruction: **no cyclic Sidon clock of order 74 carries nine marks**, so the saturated cyclic degree-nine, girth-six construction needs at least 76 hubs per bank. This is a cyclic condition, not an exclusion of general antipodal planes; see [Biggs–Ito on the two-cover at excess two](https://img1.wsimg.com/blobby/go/7f7ecfb1-a576-4549-a811-5c6d704c80c5/downloads/M1980b.pdf).

## The two signed norm identities

Suppose \(D\subset\mathbb Z/(2v)\) has \(d\) marks with distinct ordered nonzero differences and \(2v=d(d-1)+2\). The difference \(v\) is forbidden because it equals its own negative. Hence the differences exhaust every residue other than 0 and \(v\). Their mark residues modulo \(v\) are distinct. Write \(F(x)=\sum_{a\in D}x^a\), and let \(A(x)\) and \(B(x)\) be its reductions modulo \(x^v+1\) and \(x^v-1\) respectively. Thus \(A\) has exactly \(d\) nonzero coefficients in \(\{\pm1\}\), and \(B\) has exactly \(d\) coefficients one. The group-ring identities are
\[
 \begin{aligned}
 A(x)A(x^{-1})&=d\quad (\bmod\ x^v+1),\\
 B(x)B(x^{-1})&=d-2+2(1+x+\cdots+x^{v-1})\quad (\bmod\ x^v-1).
 \end{aligned}
\]
The first is the negacyclic signed weighing identity; the second is the cyclic biplane identity. They follow by summing the covered differences and folding antipodal terms before reading the frequency.

## Frobenius obstruction, including partial root coverage

Let \(p\) be an odd prime divisor of \(d\). Then \(p\nmid 2v\) since \(2v\equiv2\pmod p\). For each root \(\xi\) of \(x^v+1\) over \(\overline{\mathbb F}_p\) whose order \(s\) satisfies \(p^j\equiv-1\bmod s\) for some \(j\), inversion on \(\xi\) is Frobenius. The first identity reduces to
\[
 A(\xi)^{\,1+p^j}=0.
\]
Thus every such root is forced to be a zero of \(A\). In particular if some \(p^j\equiv-1\bmod 2v\), all \(v\) distinct roots are forced, impossible since \(\deg A<v\) and its nonzero signed coefficients survive modulo \(p\).

More generally, let \(T\) count the roots of \(x^v+1\) of the above orders. Multiplying \(A\) by a monomial modulo \(x^v+1\) preserves its zeros there, but can move the longest cyclic gap to the end. Since there are \(d\) support sites, one such gap has length at least \(\lceil v/d\rceil\); the shifted polynomial can have degree at most \(v-\lceil v/d\rceil\). Therefore even partial coverage is enough for exclusion when
\[
 T>v-\lceil v/d\rceil .
\]
Here \(T\) can be computed as a sum of \(\varphi(s)\) over orders \(s\mid 2v\) with \(s\nmid v\) that satisfy the Frobenius test.

An analogous test uses an odd prime \(p\mid d-2\), \(p\nmid v\), on the **nontrivial** \(v\)-th roots via \(B\). If \(p^j\equiv-1\bmod v\), all those roots vanish, forcing \(B\) to be a multiple of \(1+\cdots+x^{v-1}\) mod \(p\), contrary to its sparse 0/1 support with \(d<v\). The same gap-shift bound applies to partial coverage.

## First applications

At degree \(d=9\), the first possible even bank has \(v=37\) and \(2v=74\). Direct modular powering gives \(3^9\equiv-1\bmod74\). Hence it is impossible. The same test excludes the first even bank for \(d=25,49,81,169\): the corresponding pairs \((p,j)\) are \((5,21),(7,265),(3,231),(13,3549)\), respectively, with \(p^j\equiv-1\bmod(d(d-1)+2)\). Unlike the elementary square parity check, this obstruction can apply when \(d\) is already a square.
