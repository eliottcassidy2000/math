# Which occurrence of 27 is forced?

## The Collatz orbit returns to its first five-address action at step 27

Use the shortcut Collatz map, so an odd step is \((3n+1)/2\) and an even step is \(n/2\). After choosing the parity from the **integer**, the branch acts modulo five by the affine map
\[
                  O(z)=4z+3,\qquad E(z)=3z.
\]
These lie in the same twenty-element affine group as the golden Frobenius action. They generate the group: \(E\) has order four and \(O E^2\) translates by three. This gives a map from *parity words* to the group. Knowledge of \(n\bmod5\) alone does not specify the integer parity.

**FINITE-EXACT.** Start at 27 and track the return permutation on all five addresses. The first step sends 27 to 41 and has return map \(O\). The first time after step one that this same affine map recurs is **step 27**, at the integer **251**. At step 16 the orbit visits 233 with accumulated map \(z\mapsto z+1\). The shortcut map takes 70 steps to reach 1. With the ordinary odd rule \(3n+1\) it takes 111 steps, with maximum 9,232. The repository's [first-descent calculation](../collatz27_moore27_thresholds_20261129/README.md) concerns the earlier cutoff of the first value below 27, shortcut step 59. Here the cutoff is first return of the *whole accumulated affine action* to its step-one value.

## Exact cancellation failure for all actual parity cylinders

**PROVED.** Every length-\(k\) parity word occurs on exactly one residue class modulo \(2^k\). Indeed a fixed prefix sends \(n\) to \((3^o n+c)/2^k\); adding \(2^k\) to a representative toggles the next parity since \(3^o\) is odd. Each prefix therefore has two children. Every resulting cylinder meets every starting residue modulo five by the Chinese remainder theorem.

For an affine map \(g\) put \(\chi(g)=\#\operatorname{Fix}(g)-1\), precisely the integer trace in the prime calculation. With \(L_k\) the Lucas sequence, \(L_0=2,L_1=1\), the complete parity-cylinder sum is
\[
                     C_k=\sum_{|w|=k}\chi(g_w)=1+(-1)^k L_k\qquad(k\ge1).
\]
On the five-coordinate permutation space the matrix for the sum of the two branches has rows
\[
\begin{pmatrix}
1&0&0&1&0\\
0&0&2&0&0\\
0&1&0&0&1\\
1&1&0&0&0\\
0&0&0&1&1
\end{pmatrix}.
\]
Its characteristic polynomial is \(x(x-2)(x-1)(x^2+x-1)\). Remove the constant line of eigenvalue 2. The other eigenvalues are \(0,1,1/\varphi,-\varphi\), which gives the formula by taking the trace of the \(k\)th power. The check evaluates the determinant at six integers, enough for polynomial identity, and independently counts all twenty possible products through length 70.

At length 27 there are 33,558,528 words yielding a translation, of which 6,623,865 give the identity. The total signed trace is \(-439203\). All the other words have trace zero. In general the error has size \(\asymp\varphi^k\), strictly greater in exponent than \(\sqrt{2^k}\). On genuine primes only the arithmetic Frobenius chooses which of these traces to take. This parity construction is a hostile example to inferring a square-root bound solely from the availability of five addresses, an exact multiplication rule and a fresh binary bit at each step.

There is a sharp difference between making more copies and taking signed differences of layers. For any nonzero polynomial \(P(x)=\sum c_j x^j\) with nonnegative integer coefficients, \(\sum c_j C_{k+j}\) still has a nonzero coefficient of \((-\varphi)^k\). Otherwise \(P(-\varphi)=0\) and algebraic conjugation would give \(P(1/\varphi)=0\), impossible by positivity. A signed combination achieves the exact cancellation \(C_{k+2}+C_{k+1}-C_k=1\). This eliminates a specified quadratic eigenvalue in the cylinder family.

## The 27-flip length is not forced by the original marked endpoints

**FINITE-EXACT.** On the original 91-vertex host, 26 flips suffice with the original five marks, height 458761→458773, five-row indices \((45,53,62,74,79)\to(41,46,62,71,85)\), and exactly 56→57 directed pentagons at mark 8. This improves [the 27-flip witness](../growing_abc_prime_repair_20261203/REPAIR.md).

The following optimality holds in a specified endpoint family. Keep the same 16 core sites and the same 75 downstream sites. Consider all labelled copies of the old two-core-flip destination as terminal cores and all terminal transitive suffixes. Demand the original five marks, unit pentagon increase at mark 8 and correct final row sum. Within this family the minimum is **26**. Other isomorphism types of terminal core, or partitions changing which sites are in the core, are outside the minimization.

The two-core-flip destination has exactly one vertex lying on 57 pentagons, label 1, forcing old physical mark 8 to correspond to it. Minimize the arc Hamming distance over the remaining vertex bijection. In a partial assignment, matching old vertex \(i\) to target \(j\) forces \(c_{ij}\) mismatches with the already assigned sites. Let \(d_{ij}\) be the absolute difference of their outdegrees within the two remaining sets. For a completion by a bijection \(p\), at least \(\sum_i c_{i,p(i)}+\frac12\sum_i d_{i,p(i)}\) additional arc mismatches are required: a disagreement inside the remaining sets affects two vertex degrees. Taking minima separately in each row and each column of \(2c+d\), then the larger sum divided by two, is a valid lower bound. Exhaustive branch-and-bound gives 12 core flips, attained with old-to-target address list
\[
              (0,13,2,3,4,5,6,7,1,9,10,11,12,8,14,15).
\]

The core mark consequently has rank 85. Only six increasing four-tuples of exterior ranks in 2 through 75 have the required tetrahedral sum. Matching their sorted positions to the four old sorted ranks gives minimum total displacement 14, attained at \((41,46,62,71)\). This lower-bounds the Kendall distance between the two suffix orders: one adjacent interchange moves their marked occupancy by at most one unit. Stable placement of the four exterior marks attains the bound. As arc distance between transitive orders equals Kendall distance, at least \(12+14\) arcs must differ. The verifier reconstructs all 26 orientations and counts paths and rooted pentagons directly. This argument counts elementary physical flips even if intermediate boards leave the terminal family. The original first-move obstruction still forces some intermediate failure of \(H=2S+1\).

Run `python3 -B collatz_group.py` and `python3 -B repair_distance.py`.
