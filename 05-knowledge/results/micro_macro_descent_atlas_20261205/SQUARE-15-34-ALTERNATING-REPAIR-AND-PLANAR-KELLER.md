# The missing 8-to-9 route: from an odd chord to a ten-edge exchange

## 1. The +9 mark is not the transport

Let \(Q_n\) have vertices \(1,\ldots,n\), with an edge when the sum of two distinct vertices is a square. Recovering the [Pythagorean reflection orbit](../../../01-canon/theorems/THM-4510-sum-graphs-as-reflection-orbits-pythagorean-zigzags.md), the three shells \(9,16,25\) make a single path on 15 sites:
\[
8,1,15,10,6,3,13,12,4,5,11,14,2,7,9.
\]
On \(\mathbb Z/16\), \(R_{16}\) is \(x\mapsto-x\), and the active \(R_9/R_{25}\) seam is \(x\mapsto9-x\). Their product is the generator \(+9\) of the 16-cycle. The two reflection matchings unfold that cycle; remove 0 and its edge to 9, and the ends are the exposed 9 and the fixed midpoint 8 of \(R_{16}\). Thus \(+9=25-16\) is both a true composition of shell reflections and a macro step of the underlying modular chart. It is not the difference of the endpoints.

At 12, the [equal-length halves](../simplex_tournament_mod18_20261205/EQUI-DEHN-19-27-8-9.md) have shell histograms \((2,3,2)\) and \((2,4,1)\). The extra 25 in place of 16 shifts the unsigned moment by 9, but the *ordered* maps are \(x\mapsto20-x\) and \(x\mapsto21-x\). Their composition is \(x\mapsto x+1\), explaining \(8\to9\). The determinant-one lift \(R_s(x,y)=(s-x,-y)\) realizes these same transports in the plane.

## 2. Why the route through 1–3 fails, even fractionally

The only extra edge at 15 is \(1\!-\!3\), in shell 4. It closes the odd circuit \(1,15,10,6,3,1\). Its round trip is \(x\mapsto2-x\), pinning the starting value 1, so the chord is locally perfectly consistent. It is not a Hamiltonian edge.

Give the 15 vertices alternating signs in the correct path, starting \(+\) at 8. Both prescribed endpoints have sign \(+\); both chord endpoints have sign \(-\). If \(d_v\) denotes the incident weight at \(v\), for arbitrary real edge weights,
\[
\sum_v \epsilon(v)d_v=-2w_{1,3}.
\]
The required path degree vector has signed sum 0, so \(w_{1,3}=0\), even in the fractional degree relaxation. The remaining weights are forced to 1 from an endpoint. More generally if an odd-length vertex list is a prescribed Hamiltonian path and every extra chord joins two vertices in its minority sign class, the same identity forbids all extra chords in **any** Hamiltonian path: if endpoints vary, the signed sum is \(2-\epsilon(a)-\epsilon(b)\ge0\), and the chord contribution is nonpositive.

With only one extra non-square edge permitted, and with fixed endpoints, a repair through 1–3 requires removing one old edge incident to 1 and one incident to 3. The two connected reconnections use the compensating edges \(8\!-\!6\) or \(15\!-\!13\), of sums **14 and 28**. These arise by removing both predecessor edges or both successor edges in the marked path. The two mixed choices only produce a path plus a circuit. Thus there is a real doubling pair for the missing compensation, but neither edge belongs to \(Q_{15}\).

## 3. The chord does return, at two different thresholds

Exact DFS (count from each start, with early termination at 9 for the fixed-end version) gives:
- At 15–17 the only undirected paths avoid the chord, at 18–22 there is no path, and at **23** there are three undirected paths, all using \(1\!-\!3\). A witness is \(2,23,13,12,4,21,15,10,6,19,17,8,1,3,22,14,11,5,20,16,9,7,18\).
- For the *ordered* ends \(8\to9\), there is one avoiding path at 15, none at 16–32, one avoiding path at 33, and precisely **two** paths at 34, one using the chord and one avoiding it.

The two paths at 34 are:

    8,28,21,4,32,17,19,30,6,10,26,23,13,12,24,25,11,5,31,18,7,29,20,16,33,3,1,15,34,2,14,22,27,9
    8,28,21,15,1,24,25,11,5,31,18,7,29,20,16,33,3,6,10,26,23,13,12,4,32,17,19,30,34,2,14,22,27,9

Their edge difference is a single alternating ten-cycle
\(1,3,6,30,34,15,21,4,12,24,1\).
Relative to the avoiding path, the inserted chords \(1\!-\!3\) and \(6\!-\!30\) have opposite signed defects, while the other three new edges have zero signed defect. This is the actual compensation absent at 15. After cancelling matching shell labels 25 and 36, the exchange on labels is
\[
\{4,36,49\}\ \longleftrightarrow\ \{9,16,64\}.
\]
At square roots: \(2^2+6^2+7^2=3^2+4^2+8^2=89\). The equality is necessary, not luck: in any path with the same endpoints the sum of edge labels is \(2\sum v-a-b\). The next edge-label moment separates them by \(720=6!\). The signed endpoint map does not separate them either; both 33-edge words give \(x\mapsto17-x\) with the same \((x,y)\) lift.

Here is a small reproducible census (count paths by the presence of 1–3; for unordered ends divide totals by two):

    def counts(n, fixed=False):
        from math import isqrt
        E = {v: [w for w in range(1,n+1)
                 if v != w and isqrt(v+w)**2 == v+w]
             for v in range(1,n+1)}
        out = [0,0]
        def visit(v, seen, chord):
            if len(seen) == n:
                if not fixed or v == 9:
                    out[chord] += 1
                return
            if fixed and v == 9:
                return
            for w in E[v]:
                if w not in seen:
                    visit(w, seen | {w}, chord or {v,w} == {1,3})
        for v in ([8] if fixed else range(1,n+1)):
            visit(v, {v}, False)
        return out

## 4. The lattice certificate and what it actually transports to Keller

For any connected graph let \(B\) be the integer matrix sending edge weights to vertex degrees, with columns \(e_i+e_j\). Choose a spanning tree and its alternating signs. Modulo the tree columns the vertex lattice is \(\mathbb Z\): every basis vector reduces to \(+e_{\rm root}\) or \(-e_{\rm root}\), with no other relations. An extra edge projects to 0 or \(\pm2\). Consequently:
- in a bipartite board the cokernel is \(\mathbb Z\);
- in a nonbipartite board it is \(\mathbb Z/2\);
- the kernel, not the torsion quotient, is where a degree-preserving exchange lives.

At 15, \(B\) is square with Smith factors \(1^{14},2\), so the chord closes an index-two lattice but supplies **no kernel direction**. At 34, the union of the two paths has 38 edges, is nonbipartite, still has cokernel \(\mathbb Z/2\), and has a rank-four kernel, now with the displayed realizable alternating exchange. Thus the same torsion does not predict route uniqueness. This is the discrete solvability gap behind the old distinction between a possible local passport and actual global gluing, e.g. the [higher-cusp complement proof](../planar_jc48_sep06_global_curve.md). The count of sheets, index, and admissibility of a labeled exchange are three different tests.

There is a literal algebraic lift of the 15-board matrix: exponentiate its edge equations to \(z_i z_j=c_{ij}\) on a complex torus. Along a spanning tree all vertex variables are Laurent monomials in the root variable and the edge targets. Closing the odd chord determines the square of the root variable. Smith reduction therefore isolates a **two-sheeted monomial factor**, not a second route on a linear graph. Its two-variable constant-Jacobian rational model is
\[
(u,v)\longmapsto (u^2,v/(2u)).
\]
Its determinant is one on \(u\ne0\), its deck operation is \((u,v)\mapsto(-u,-v)\), and the missing divisor is essential. This is the smallest instance of the repository's [separated rational Keller models](../../../01-canon/theorems/THM-3567-separated-rational-keller-maximal-observable-nodal-completion-no-go.md).

**Chart-independent polynomial test.** A polynomial Keller map over \(\mathbb C\) cannot make a nonsquare rational function on the target into a square. More generally it induces an injection on rational \(\ell\)-power classes for every prime \(\ell\). To see it, factor a rational target function into irreducible polynomials with integer exponents. Each irreducible pulls back to a nonconstant polynomial whose factors have multiplicity one: étaleness preserves reduced divisors, or use a generic smooth point of the target divisor and the chain rule. Pullbacks of two distinct irreducible divisors share no source factor, since a Keller map is quasi-finite and cannot send a source curve into their finite intersection. Thus every target exponent is copied to at least one affine source divisor unchanged. Over \(\mathbb C\) the constants give no obstruction. This elementary power-class proof is consistent with [the stronger regular-quotient and inertia theorem in THM-2633](../../../01-canon/theorems/THM-2633-derangement-character-obstruction-and-d4-keller-exclusion.md) and the [squarefree pullback characterization](https://www.sciencedirect.com/science/article/pii/S0022404912002058).

In particular, if a candidate planar Keller pair is **exactly** a monomial map with exponent matrix \(M\) in rational coordinates on both source and target, \(\det M\) must be \(\pm1\). If \(\ell\mid\det M\), a nonzero row combination modulo \(\ell\) gives a target coordinate monomial which is not an \(\ell\)-th power but becomes one on pullback. Unimodularity gives a birational map; a birational polynomial Keller map is an automorphism by Zariski's main theorem (étale birational is open immersion, and a missing divisor would give a prohibited nonconstant unit; functions on the codimension-two complement extend). The same test excludes an actual index-two character block even if that Kummer factor is found in nonstandard rational coordinates.

The **exactness condition cannot be dropped**: \(F(u,v)=(u+v^{2m},v)\) is a polynomial automorphism but has an even square as the leading term of its first coordinate in many weights. Leading squares, equal determinants, and matching endpoint transports are local checks, not evidence of a global deck factor. For the general plane problem the next useful step is to turn a proposed boundary square into a genuine rational power, or else track the nonabelian transitions that prevent such a global square. This follows the actual [boundary framework for planar Keller maps](https://people.math.binghamton.edu/borisov/documents/papers/frameworks_v3.pdf); it does not settle the planar Jacobian conjecture.