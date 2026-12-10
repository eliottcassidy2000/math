# The two triangle-closure rails have different exact periods modulo 19

December 10, 2026. The [path-cover tomography basis](tournament_path_cover_tomography_by_repeated_strong_triangle_closure_20261210.md) makes it possible to read the exact modular clock of repeated strong approximation, not just its growth.

Let \(h_k=H(T^k(B))\), with \(T(B)\) the directed-triangle closure. Starting from a **single vertex**, the least period of \(h_k\bmod19\) is
\[
 19^8-1=16\,983\,563\,040.
\]
Starting instead from a **transitive pair**, the least period is
\[
 19^4-1=130\,320.
\]
Both periods start at \(k=0\), with no preperiod. This is an exact finite recurrence distinction between the two initial sizes, not a statement about Collatz or an infinite-field zero law.

## Finite representation and why the observed period is minimal

An integer polynomial profile reduced modulo \(p\) is a function on \(\mathbb F_p\). The operator \(f(m)\mapsto m(f(m+1)+mf(m)-f(m-1))\) is well-defined on such functions and preserves parity and zero value at \(m=0\). For odd \(p\), the odd and even-zero sectors both have dimension \(d=(p-1)/2\). The central-factorial basis is respectively \(p_0,\ldots,p_{d-1}\) or \(q_0,\ldots,q_{d-1}\) from the tomography note, because the next polynomial vanishes on all field residues. The two initial profiles are the zeroth basis vectors \(p_0=m\) and \(q_0=m^2\).

The raising coefficients are all 1 and the lowering coefficients \(2j^2(2j+1)\) or \(2j(j+1)(2j+1)\) are all units for \(1\le j<d\). Thus the initial vector is cyclic, and the scalar observation at \(m=1\) is observable: its first \(d\) iterates on the basis form the same triangular matrix with unit diagonal products. If the observed sequence repeats with period \(P\), its first \(d\) equalities show \((\mathcal L^P-1)\) kills the initial vector; cyclicity makes it kill the whole sector. Therefore the state operator order, not just a divisor, is the observed period.

## Exact factorization modulo 19

The sector characteristic polynomial follows from the tridiagonal continuant: \(D_0=1,\ D_1=X-a_0,\ D_{j+1}=(X-a_j)D_j-b_jD_{j-1}\). The coefficients are \(a_j=j^2+6j+3,\ b_j=2j^2(2j+1)\) in the odd sector and \(a_j=j^2+6j+5,\ b_j=2j(j+1)(2j+1)\) in the even-zero sector. All factors below are written in ascending coefficient order.

| Sector | Irreducible factor | Order of \(X\) modulo that factor |
|---|---|---:|
| Odd | \((4,1)\) | 18 |
| Odd | \((14,11,13,16,13,18,18,5,1)\) | \(19^8-1\) |
| Even-zero | \((1,1)\) | 2 |
| Even-zero | \((5,1)\) | 18 |
| Even-zero | \((13,1)\) | 9 |
| Even-zero | \((10,18,1)\) | 72 |
| Even-zero | \((2,18,18,11,1)\) | \(19^4-1\) |

The factors are squarefree and none contains zero. The displayed largest order is a multiple of every other order in its sector. For the irreducibility replay on degrees \(2,4,8\), check \(X^{19^d}=X\) modulo the factor and \(\gcd(X^{19^{d/2}}-X,f)=1\); these degrees have no other prime divisor. To certify the orders by modular powering, the candidate group orders factor as
\[
 19^2-1=2^3 3^2 5,\quad
 19^4-1=2^4 3^2 5\cdot181,\quad
 19^8-1=2^5 3^2 5\cdot17\cdot181\cdot3833.
\]
For each proposed order, the power at that order is 1 and division of the exponent by any prime divisor gives a value other than 1. This is also a short way to reproduce both periods without generating even a small fraction of either sequence's terms.
