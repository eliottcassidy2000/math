# Exactly which tournaments have only symmetric tilings?

**Proved, all orders.** The only strongly connected pure-symmetric tournaments are the singleton, the directed triangle, and the cyclic regular tournament on five vertices. A class is pure-symmetric if every representative tiling is fixed by reflection of its marked Hamiltonian path. The full pure-class generating function, including the empty convention, is
\[
                          \frac{1+z+z^3+z^5}{1-z^2-z^6}.
\]
This upgrades the [component lower bound and size-nine counterexample](../metagraph_component_condensation_20261129/README.md) to an exact classification.

## The constraint from one spanning cycle

A tiling is fixed precisely when the permutation reversing its marked Hamiltonian path is an anti-automorphism. In a strong tournament take a spanning directed cycle and index it modulo \(n\), in directed order. Cutting the cycle in two consecutive places gives two Hamiltonian paths. Their reversing permutations, if both are anti-automorphisms, compose to the rotation by two. Hence a pure-symmetric strong tournament admits this rotation as an automorphism. Tournament automorphism groups have odd order: an involutive nonidentity automorphism would swap two vertices and reverse their arc. In particular \(4\mid n\) is impossible.

There is a useful test in these coordinates. If swapping two positions of the path \(0,1,\ldots,n-1\) preserves all its consecutive directed arcs, and the two positions are disjoint from their reflected pair under \(\rho:i\mapsto n-1-i\), the new path is not symmetric. In fact its reversal is \(t\rho t\) for the transposition \(t\); composing with \(\rho\) would give the forbidden involutive automorphism \(t(\rho t\rho)\). For a swap at distance \(r\ge3\) with \(r\le n-2\), we can use positions \(0,r\) unless \(n\) is odd and \(r=(n-1)/2\), when we use \(1,r+1\) (in the odd-case argument \(n\ge7\)). These choices are disjoint from their reflected pair.

## Odd order: two cyclic changes of coordinates suffice

Let \(n=2m+1\ge7\). Rotation by two is transitive, so the tournament is circulant: \(i\to j\) means \(j-i\in S\), with exactly one of \(k,-k\) in \(S\), and \(1\in S\). For a candidate swap at distance \(r\) as above the only changed consecutive arcs have step \(r+1\) or \(1-r\). The sufficient condition \(r+1\in S,\ r-1\notin S\) is therefore impossible in a pure class. In particular the even steps \(2,4,\ldots,2m\) form a nonincreasing membership word. They have the form \(2,4,\ldots,2t\) in \(S\), with \(0\le t\le m-1\) since \(2m\notin S\). Negation determines the odd steps.

If \(t=0\), the odd steps are all present. Reindex by the cycle of step \(-2\) to turn the step set into \(\{1,\ldots,m\}\), whose even threshold is \(\lfloor m/2\rfloor\). Thus we can assume \(1\le t\le m-1\) and reindex by the spanning cycle of step 2. The new step set is
\[
                    S'=\{1,\ldots,t\}\ \cup\ \{m+1,\ldots,2m-t\}.
\]
If \(t\le m-2\), the step \(m-1\) is missing and \(m+1\) is present, so the swap at distance \(m\) supplies a nonsymmetric path in these coordinates. If \(t=m-1\), then \(S'=\{1,\ldots,m-1,m+1\}\). For \(m\ge4\) it has between 1 and \(m-2\) even elements. It either violates the necessary even-threshold condition already, or the same reindexing and swap argument applies with this smaller threshold. The one exceptional branch is \(m=3,t=2\), with \(S=\{1,2,4\}\) mod 7. Its path \(0,1,2,4,5,6,3\) has \(0\to2\) but not \(5\to3\), so is not symmetric. This excludes every odd order at least seven.

## Even order: reroute the alternating spanning cycle

The remaining even case is \(n=2m\) with \(m\ge3\) odd. Separate the alternating positions into \(A_i=2i,\ B_i=2i+1\) for \(i\) modulo \(m\). Rotation by two gives circulant tournaments within the two layers. Their step sets are the **same** \(S\), since the anti-automorphism \(\rho\) interchanges the layers and reverses their index order. Write \(K=\{j-i:A_i\to B_j\}\); the spanning cycle has \(0\in K,-1\notin K\).

If an intra-layer step \(s\notin S\) is followed by \(s+1\in S\) with \(1\le s\le m-2\), swapping positions at distance \(2s+1\) works. All changed consecutive arcs are now inside a layer, at step \(s+1\) or \(-s\), so this is the same forbidden transposition. It follows that \(S=\{1,\ldots,(m-1)/2\}\) in any alternating spanning-cycle coordinates in a pure tournament.

Since \(K\) is nonempty and proper, choose \(k\in K\) with \(k+1\notin K\). Then \(A_i\to B_{i+k}\to A_{i-1}\) generates another alternating spanning cycle, now progressing by step \(-1\) on \(A\). In the new coordinates the step set within \(A\) is \(-S\); the preceding transposition test demands the same initial interval \(S\), contradiction. No even strong order is pure.

## Strong one-tiling classes and assembly

At order three the directed triangle is pure and has one tiling. At order five the pure class must be circulant with step 1 in \(S\). There are just the step sets \(\{1,2\}\) and \(\{1,3\}\), isomorphic by a cyclic multiplier. In the former, up to translation the paths are \(01234,02341,02413\), each symmetric; there are three different tilings. A nontrivial strong class with exactly one tiling must be odd and pure: rotate a spanning cycle by one, which must give the same tiling and hence an automorphism of order \(n\). So the tournament is odd circulant and self-converse by index negation; its only tiling is fixed.

Now apply the ordered strong-component decomposition. For a self-converse class the component sequence is a left word, a strong self-converse middle (or empty), and the reversed converse right word. If the left tiling-count product is \(M\) and the middle has \(s_0\) tilings of which \(f_0\) are reflected, the total and reflected counts are \(M^2s_0\) and \(Mf_0\). Equality requires \(M=1\) and \(s_0=f_0\). Thus the left word is exactly an arbitrary word of singleton and triangle blocks, and the middle is empty, a singleton, a triangle, or the cyclic five. This gives the stated generating function; the orders 9–15 have exactly **6, 4, 9, 6, 13, 9, 19** pure classes. This is an isomorphism classification, not a sampling law.

The [rotation replay](pure_rotation.py) independently generates every candidate from the oriented cycle, the rotation by two and the cycle reflection through order 23, then looks for a path with no reversing anti-automorphism. The proof does not depend on those bounds.

### What this says about Hamiltonian counts

Path counts multiply across the ordered components. A triangle contributes 3, and the cyclic five contributes 15. If \(u,v\) record the exponents of 3 and 5 in the path count, the refined series is
\[
                   \frac{1+z+uz^3+uvz^5}{1-z^2-u^2z^6}.
\]
Consequently the pure-symmetric spectrum is exactly \(\{3^j:j\ge0\}\cup\{15\cdot9^j:j\ge0\}\). Thus 7 and 21 cannot occur on this stratum, but neither can almost all odd realizable counts. The purity classification is not a reduction of Chan–Pak to those two holes.
