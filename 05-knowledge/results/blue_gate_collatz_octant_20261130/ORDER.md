# Ternary descent forces full multiplicative order on the inside branch

**PROVED.** Let \(p>5\) be prime and let \(Z_{(p+3)/2}\) be the first blue gate on the residues \(0,\ldots,(p+1)/2\). Choose the sign \(\epsilon\in\{\pm1\}\) with \(p\equiv\epsilon\pmod3\). A gate Hamilton path that also follows signed accelerated Collatz edges
\[
       x\longmapsto 2^{-k}(3x+\epsilon)\pmod p,\qquad k\ge1,
\]
with \(k\) allowed to vary per edge, exists **if and only if 2 is a primitive root modulo \(p\)**. This gives an unconditional prime-by-prime characterization. The proof uses finite-field arithmetic and the path decomposition of the first gate.

## Why an initial interval of multiplicative ratios is forced

Put \(H=\langle2\rangle\le\mathbb F_p^\times\) and \(t=(p-\epsilon)/3\). This even integer lies strictly between zero and the maximum label. Its only possible successor under the modular formula is 0, and it is the only possible predecessor of 0. If a gate path starts at zero it must ascend through successive unused vertices and gets stuck at \(t\). Consequently the pair \(t\to0\) must occur. A gate path reads increasing consecutive blocks in decreasing block order. The block ending at \(t\) can start at some \(j\ge1\), and the remaining block must be \([0,j-1]\). Hence at most one of the unit ascents from 0 through \(t\) is absent. [First-gate path decomposition](../blue_gate_spectrum_20261117/README.md)

Write \(y=x+1\), so the ascent is available precisely if
\[
 R_\epsilon(y)=\frac{3y-3+\epsilon}{y}\in H .
\]
For \(1\le y\le t\), substituting \(3t\equiv-\epsilon\) gives \(R_\epsilon(y)=-3(t+1-y)/y\). The involution \(y\mapsto t+1-y\) has no fixed points and the product of the two readings is 9. For \(t\ge4\), at most one failed test leaves a whole good pair, so \(9\in H\). Each pair must thereafter have zero or two failed tests. **Every reading on this interval belongs to \(H\).**

## The descent uses multiplication by two to fill all ternary digits

Suppose first that \(p\ge79\). Put \(L=t\) for \(\epsilon=+1\), and \(L=t/2\) for \(\epsilon=-1\). Since \(R_-(2y)=R_+(y)\), all readings \(R_+(y)=(3y-2)/y\) through \(L\) belong to \(H\). Here \(L\ge6\), hence \(R_+(6)=8/3\) forces \(3\in H\). For \(y\le\lfloor L/2\rfloor\), the readings at \(y\) and \(2y\) are respectively \((3y-2)/y\) and \((3y-1)/y\). We obtain
\[
        y\in H\quad\Longrightarrow\quad 3y-2,\ 3y-1,\ 3y\in H .
\]
Starting at 1 and inducting on the child index now gives \([1,N]\subset H\), where \(N=3\lfloor L/2\rfloor\). The child 1 is the seed and all other children have strictly smaller parent \(\lceil x/3\rceil\). For the positive sign \(N=(p-1)/2\). For the negative sign the possibilities are \(N=(p+1)/4\) or \((p-5)/4\) according to \(p\bmod12\).

An elementary interval lemma completes the argument. Put \(m=\lfloor\sqrt p\rfloor\). Any subgroup containing the integers 1 through \(2m\) is all of \(\mathbb F_p^\times\). Indeed \(1\le p-m^2\le2m\), so both \(-m^2\) and \(m^2\) belong and hence so does \(-1\). For \(2m<x<p\), write \(p=ux+r\) with \(0<r<x\) and \(1\le u\le m\). Strong induction gives \(x=-r/u\in H\). At \(p\ge79\) even the smaller lower bound \((p-5)/4\) exceeds \(2\sqrt p\). This proves the full-order necessity at every such prime, using no character-sum estimate.

## The short initial range

The table contains all primes \(5<p<79\) for which \(H\) is proper. Two missing mandatory ratios already exclude the last seven rows. The entries are indices \(y=x+1\).

| \(p\) | Index of \(H\) | Two failures or remaining obstruction |
|---:|---:|---|
| 7 | 2 | Top ascents \(2\to3,3\to4\) both fail |
| 17 | 2 | Top ascents \(7\to8,8\to9\) both fail |
| 23 | 2 | 1, 3 |
| 31 | 6 | 3, 4 |
| 41 | 2 | 3, 5 |
| 43 | 3 | 3, 4 |
| 47 | 2 | 1, 3 |
| 71 | 2 | 1, 5 |
| 73 | 8 | 3, 4 |

In the first two cases the top two vertices would be consecutive singleton blocks. These cannot be consecutive on a gate Hamilton path, since the edge between adjacent labels points upward. The [small exact calculation](ORDER.py) reproduces the whole table by repeated doubling.

For sufficiency let \(H=\mathbb F_p^\times\). Each nonzero numerator can reach every nonzero target. With \(M=(p+1)/2\), use the gate path consisting of the three increasing blocks \([t+1,M],[1,t],[0,0]\) in that order. Here \(t\ge2\), the transition \(M\to1\) descends by at least two, and the last step is exactly \(t\to0\). All nonzero-target steps therefore execute with some positive halving exponent. The statement about modular paths also yields finite integer trajectory segments: for any chosen finite list of halving exponents the odd starting residues realizing them form one residue class modulo a power of two. By CRT it can be combined with the specified starting residue modulo \(p\). [Finite Collatz word lifts](../session255_modular_collatz_20261111/finite_infinite/PROOF.md)
