# Pollock moment gaps in all three correction-spectrum regimes

nemenyi, 2026-12-10. The adjacent-plane correction cubic is
\[
 F_{A,B}(k)=40k^3+25k^2+(5-2A)k+2B .
\]
Its Galois group controls the frequency of available correction levels, but that is a different condition from local solubility of the original moment pair. Here are genuine, everywhere-local, nonintegral moment gaps in all three nonresonant spectral regimes:
  
| Pair \((A,B)\) | Cubic over \(\mathbb Q\) | Number of positive correction levels \(r\le X\) |
|---|---|---|
| \((244,-87)\) | Rational but not integral root | \(\lfloor X\rfloor\) exactly |
| \((16,9)\) | Irreducible, group \(S_3\) | \(\sim C X(\log X)^{-1/3}\) |
| \((505,-540)\) | Irreducible, group \(C_3\) | \(\sim C' X(\log X)^{-2/3}\) |

Here a level \(r\) means normalized correction \((r/40)^{1/3}\), as in the [adjacent-plane spectrum](pollock_tetra_adjacent_plane_resonance_spectrum_20261210.md). Both constants are positive. The first row shows that **even admitting every level** does not imply an integral root or a solution at the original center. The third row verifies that the cyclic exclusion regime occurs for a genuine Hasse gap, not just a pair failing a local test. This concerns the moment method, not a counterexample to [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. Real, local, and integral checks

On the sum-zero five-coordinate lattice let \(A=\sum u_i^2/2\), \(B=\sum u_i^3/6\). The [original \((16,9)\) example](https://github.com/eliottcassidy2000/math/commit/991eea48c8b6f319c08736a45ae8b09adf5205d3) already has the required real and local witnesses. The two new pairs satisfy \(|B|<A^{3/2}/\sqrt{10}\), the real moment condition. The [dyadic classification](https://github.com/eliottcassidy2000/math/commit/37213d8afca1f97fe9e12978aa388ca76621d58a) gives the regular four-odd chart for \((244,-87)\) because \(A=0\bmod4\) and \(B\) is odd. For \((505,-540)\) the two-odd chart applies: \(A\) is odd and \(B\equiv(A-1)/2\bmod2\). Both pairs are in the [regular 3-adic chart](https://github.com/eliottcassidy2000/math/commit/b757a5c238203b0c91adb24fc1b1a3b4467ec6bb), \(A=1\bmod3,\ B=0\bmod3\).

The same odd-prime classification leaves only the following exceptional primes above three to test. Explicit residue witnesses are:

| \(p\) | \((244,-87)\) | \((505,-540)\) |
|---|---|---|
| 5 | \((0,2,2,2,4)\) | \((0,1,2,3,4)\) |
| 7 | \((0,3,6,6,6)\) | \((3,4,4,4,6)\) |
| 11 | \((0,2,2,2,5)\) | \((0,0,5,7,10)\) |
| 13 | \((0,2,4,8,12)\) | \((0,6,11,11,11)\) |
| 19 | \((1,1,3,4,10)\) | \((0,10,15,15,17)\) |
| 23 | \((0,11,18,19,21)\) | \((0,1,5,20,20)\) |
| 47 | \((0,0,19,33,42)\) | \((0,6,23,29,36)\) |

Each tuple has three distinct coordinates, hence the Jacobian of \((\sum u_i,A,B)\) has a nonzero Vandermonde minor and the point lifts. Yet neither moment pair has an integer tuple. The following exhaustive check uses only three loops. If the last two coordinates have prescribed sum \(T\) and sum of squares \(S\), the difference of the two has square \(2S-T^2\); this reconstructs the sorted tail uniquely when feasible.

~~~python
from itertools import combinations_with_replacement
from math import isqrt

def moments_at(A):
    n = isqrt(2*A)
    result = []
    for a,b,c in combinations_with_replacement(range(-n,n+1), 3):
        T = -a-b-c
        S = 2*A-a*a-b*b-c*c
        D2 = 2*S-T*T
        if D2 < 0:
            continue
        D = isqrt(D2)
        if D*D != D2 or (T-D) % 2:
            continue
        d,e = (T-D)//2,(T+D)//2
        if not (c <= d <= e <= n):
            continue
        result.append((a**3+b**3+c**3+d**3+e**3)//6)
    return result

for A,B,count in [(16,9,7), (244,-87,45), (505,-540,102)]:
    values = moments_at(A)
    assert len(values) == count and B not in values
~~~

These are fixed-center scalar obstructions as well, for all sufficiently large centers: the [positivity and moment-separation estimate](pollock_tetra_tight_balance_hasse_gap_20261210.md#1-turn-a-joint-obstruction-into-a-scalar-obstruction) forces exactly \((A,B)\) on the center plane for the targets \(N_M=5P(M)+AM+B\).

## 2. The odd-prime tests for the correction levels

For any factorization of \(r\) in the exact paired chart, the dyadic target for \(F_{A,B}\) is even. Every such target is attainable at any dyadic precision: \(F\) is even on integers, \(F'\) is odd, and each of the two residues mod 2 therefore lifts to a solution of \(F(k)=t\) over \(\mathbb Z_2\) for every even \(t\). The odd part of the factor-pair congruence simply asks that \(F\) have a root modulo the odd part of \(r\). Thus for distinct terms the level set differs only by deleting \(r=1\): when \(r>1\), the unequal factors \(1,r\) are available whenever the odd condition holds.

**Rational root without bounded correction.** At \((244,-87)\),
\[
 F(k)=(8k+29)(5k^2-15k-6).
\]
The quadratic has discriminant 345, and the only rational root is \(-29/8\). In particular there is no integer root, but that rational root is integral in every odd local ring. Every level is therefore allowed (except \(r=1\) if terms must be distinct). The local root at 2 can be chosen separately; it need not be obtained by embedding \(-29/8\).

**Cyclic gap.** At \((505,-540)\), \(F=5G\) with
\[
 G(k)=8k^3+5k^2-201k-216,\qquad
 \operatorname{disc}(G)=14547^2=(3\cdot13\cdot373)^2 .
\]
The residues of \(G\) at \(0,\ldots,4\) modulo 5 are \(4,1,1,2,2\), proving irreducibility. The discriminant is nonzero and square, so its splitting group is \(C_3\). At unramified odd \(p\) outside \(3,5,13,373\), a root exists exactly when Frobenius is the identity, and then it lifts to every power. For the excluded odd primes:
- \(3\) has the simple root \(2\) for \(G\) modulo \(3\), hence all exponents are allowed.
- \(5\) is allowed to exponent one only, because of the scalar factor and the absence of a root for \(G\bmod5\).
- At \(13\) and \(373\) the sole roots of \(G\) are \(9\) and \(264\) respectively, with derivative zero there. The values modulo the square of the prime are \(156\) and \(16412=44\cdot373\), respectively. Every candidate lift gives the same nonzero value modulo the square, so these primes also are allowed only to exponent one.

Thus the cyclic row has an explicit prime-power test, not just an exponent in a density asymptotic. The admissible-level indicator is multiplicative. Its prime mean is \(1/3\) by Chebotarev, since only the identity class fixes a root in this cyclic cubic. The [Loughran–Matthiesen Frobenian mean-value theorem](https://ems.press/journals/jems/articles/12404765) gives the displayed \((\log X)^{-2/3}\) factor. For \((16,9)\), \(F\) has no root mod 11, and its discriminant is \(-20264895\). The \(S_3\) identity and three transpositions fix a root; the two 3-cycles do not. The same argument gives prime mean \(2/3\) and exponent \(-1/3\); finitely many exceptional prime powers only affect the positive constant.

## Archive bridge

The [Gaussian content-curvature notebook](https://github.com/eliottcassidy2000/math/commit/ffd3822a2420ecc1b5282d6c2e04586c8a727735) motivates stripping content before reading local geometry. Here the distinction is concrete: the content 5 of the cyclic correction polynomial buys exactly one power of 5, while its primitive cyclic field controls the infinitely many unramified choices. The original moment chart has a different local test and is soluble at every prime in both examples. The two root tests should not be conflated.
