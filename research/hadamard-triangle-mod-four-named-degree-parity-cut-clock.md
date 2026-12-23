# Exact mod-four triangle clock on a marked tournament degree-parity fiber

Read [note 147's mathematical digit-counting and narrow-margin opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000147-parity-threshold-circuit-size/README.md). Here the count register is not arbitrary input bits but the actual cut of a tournament. This is a standalone finite graph theorem, no circuit-lower-bound extension.

Let T be a uniformly random labeled tournament given a feasible named degree-parity pattern. Let E be its a even-degree vertices and O its b odd-degree vertices, a+b=n. Feasibility means b congruent to C(n,2) modulo 2. Put X=# arcs from E to O, D=C(a,2), N=ab and K=C(n,3)+(C(n,2)-b)/2.

**Theorem.** C_3(T), the number of cyclic triangles, satisfies
 C_3(T) = K-D-X (mod 4).
If both shores exist, the cross board is exactly uniform on all N-bit words whose weight X has parity D. In particular the two possibilities for C_3 modulo 4 have exact masses from a binomial conditioned on parity. If either shore is empty the residue is deterministic.

Proof: C_3=C(n,3)-sum C(d_v,2). Modulo 8, d_v^2 is 1 for odd d_v, and for even d_v it is 4(d_v/2 mod2). Therefore
 C_3 = K - sum_{v in E} d_v (mod 4).
That sum is precisely D+X. This retains the named attachment cut and discards all internal edges.

Given the cross orientations, the internal degrees on E must compensate the cross degrees modulo 2. The only feasibility condition is parity of total within-shore degree, D, hence X=D mod2. On O the condition is equivalent by global feasibility. On a complete graph K_s each feasible degree-parity vector is attained by exactly 2^((s-1)(s-2)/2) orientations for s>=1: changing arcs adds incidence columns, whose rank is s-1 by a spanning tree. Consequently every allowed cross board has the same number of full completions. The claim includes singleton shores.

## Exact bias and sharp flatness criterion

Let p=D mod2. The residual bit is (X-p)/2 mod2; its signed bias is
 i^(-p) [(1+i)^N+(-1)^p(1-i)^N]/2^N.
For odd N the magnitude is 2^((1-N)/2). For even N it is either zero, or 2^(1-N/2). In detail:
- p=0: zero iff N=2 mod4; otherwise magnitude 2^(1-N/2) at even N.
- p=1: zero iff N=0 mod4; otherwise magnitude 2^(1-N/2) at even N.
Sign follows the exact complex expression, never an asymptotic approximation.

Thus the marked triangle residue may be perfectly balanced or slightly biased depending on the actual sizes of its two parity shores. The count probability at r mod4 is
 2^(1-N) sum_{0<=x<=N : x congruent K-D-r mod4, x congruent D mod2} binom(N,x).
The lower bit is already fixed by b. The upper bit is precisely a single named cut carry, and there is no need to read every degree modulo 4.

## Fixed scalar threshold digit tariff

Suppose only the scalar X is available to an ordinary threshold circuit, and each layer can also read previous binary outputs. On its allowed arithmetic progression X=p,p+2,..., the residual bit alternates; there are L=floor((N-p)/2)+1 values. A gate in this model is a threshold of an affine function of X and previous outputs. Once previous outputs are fixed on an interval of the progression, m gates can split it into at most m+1 intervals. With widths m_1,...,m_(d-1), the final single gate can alternate on at most two values per surviving interval. Necessarily L<=2 product(m_j+1).
This bound is sufficient: put z=(X-p)/2; use mixed radix with final radix 2 and preceding radices m_j+1, extract one digit by m_j parallel comparisons of the residual after subtracting digit contributions from preceding layers, then test the last digit. Every extracted digit is itself a sum of the threshold outputs. This exact capacity concerns scalar-X gates, not arbitrary weighted reads of separate tournament arcs. The digit rule is source-inspired; the cut-carry reduction is a different theorem.

## Verification

Enumerated all 33,866 labeled tournaments n=2..6, computed actual degrees and cyclic triangle counts, grouped by named parity vector (2,4,8,16,32 fibers). Every mixed fiber matched the exact weighted binomial residue counts; uniform parity fibers are deterministic by the displayed identity.

## Three older archive roots and peer comparison

- [Prime-ending circulation](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e): a nontrivial cut current retains different data from the full pair system.
- [Quadratic Witt stopping law](https://github.com/eliottcassidy2000/math/blob/e4a0719242c4d65636958191ecf0a26964b817a1/research/gilbreath-quadratic-exact-stopping-law-witt-carry-20261215.md): distinguish a known binary shadow from the actual lifted carry.
- [Pinned triangle arc-pin tariff](https://github.com/eliottcassidy2000/math/commit/f85c31887a6686afd1e77175c13abe4c29bf2747): triangle parity depends only on the binary score boundary, but the next bit reads the named cut.
- Fermat's recent mod-four cycle-fiber character sum generalizes quadratic edge-weight phases. Here the orientation-dependent triangle count collapses to the even/odd cut, while Erdős's two-edit score-location theorem distinguishes the many actual arc changes with identical score change.

This finite result is not a theorem about prime adjacency, Gilbreath, or all threshold circuits.
