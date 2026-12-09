# A ternary port condition for Chan–Pak and the nine-block square-sum test

2026-12-09. **PROVED:** pointed-set refinement of the inherited shared-triangle construction, exact return formulas for its seam ports, a family with unit defect, an 3-divisible-root-sector description of the scale-nine square graph, and a port obstruction to a literal ternary version of the inherited nice-pair construction. **FINITE-EXACT:** one positive three-digit tournament row and failure of immediate reuse on all its canonical children; the remaining all-even square-sum transition check. **OPEN:** eventual coverage by a common returning tournament state; any stronger marked ternary induction starting at 25.

Read with the [four-vertex cube and tetrahedron](sun_tetrahedron_twin_sandwich_cube_dissection_20261209.md), the [23-cell with three exits and one forbidden joint request](simplex_tournament_mod18_20261205/THREE-PLUS-ONE-PORTS.md), and the [attachment atlas for the repair at 25](twenty_four_attachment_relays_20261207/README.md). For the exact tournament arithmetic, the closest ancestor is the [Dec 1 anchored ternary bypass](chanpak_anchored_ternary_bypass_20261201/README.md); see also the [endpoint-matched ternary fans](../../session194/ternary-fans/PROOF.md), [matched step of six](chanpak_ternary_emptying_20261115/MATCHED_TERNARY_REPAIR.md), and [physical finite-set carries](chanpak_f1_physical_carry_20261114/f1.md). This note does not re-claim the disjoint-triangle obstruction or the earlier two-parameter seeds as new.

## 1. The important fourth state is the return, not a fourth digit

The [Chan–Pak question](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) concerns attaining every odd \(H\) except 7 and 21. To implement the three digits \(3h,3h+2,3h+4\), a legal row of children needs a parent state that records how the next attachment can read it. Scalar \(H=h\) is not that state.

In a one-vertex orientation cube, let \(x_i=1\) if old vertex \(i\) beats the apex. The positive odd-cycle packing formula of [Grinberg–Stanley](https://arxiv.org/abs/2307.05569) puts the count in directed-cut form
\[
 H(T_x)=H(R)+2\sum_{i\ne j} w_{ij}x_i(1-x_j),
 \qquad
 w_{ij}=\sum_{\substack{P:j\leadsto i\\ |V(P)|\ \mathrm{even}}} H(R-V(P)).
\]
An apex-bearing odd cycle determines exactly that even-order path, and at most one apex cycle is used. In particular changing two bits has fixed oriented mixed difference \(-2(w_{ij}+w_{ji})<0\): the arc between \(i,j\) alone contributes to one of the weights. The cubic Walsh coefficient vanishes, but every genuine two-coordinate face has a nonzero mixed term (reversing one local convention reverses the sign). Thus three legal local alternatives really need a marked interaction or a selected collision; two independent \(+2\) toggles at the same apex cannot just be combined as \(+4\). The neutral eight-vertex face in the earlier cube work used edge switches not sharing the apex.

A stronger inherited gate applies to disjoint \(B,C_3\) kept as induced subtournaments. If the triangle sees every outside vertex uniformly, its cyclic rotation acts freely on Hamiltonian words and \(3\mid H\). If some outside vertex has mixed contacts, the inherited [shared-pivot merge](chanpak_anchored_ternary_bypass_20261201/README.md) gives \(H\ge5H(B)\): combine a path of \(B\) with any of the five paths of the strong four-vertex board at the pivot. Hence no rewriting of the disjoint triangle's cross arcs attains either shifted digit for \(h>1\). The successful \(K_4\) cell is not equivalent to independently pasting three old graph paths or three SCCs.

## 2. The overlap has an exact pointed-set decomposition

For a tournament \(T\) with marked vertex \(t\), let \(\mathcal A_t\) be the finite set of ordered pairs \((Q,P)\) of disjoint directed paths covering \(T\), with \(P\) starting at \(t\) and \(Q\) allowed empty. Let \(\mathcal V_t\subseteq\mathcal A_t\) consist of seam-valid pairs, where \(Q\) is empty or its last vertex beats \(t\). Concatenation identifies \(\mathcal V_t\) with \(\operatorname{Ham}(T)\), by cutting immediately before \(t\). Define the missing seam set \(\mathcal M_t=\mathcal A_t\setminus\mathcal V_t\), \(M_t=|\mathcal M_t|\).

Append \(u,v\) after \(T\) in order \(u\to v\), but reverse \(t\to v\) to \(v\to t\). Thus the triangle \(tuv\) shares the mark rather than remaining disjoint. There is a direct bijection of **actual Hamiltonian words**:
\[
 \operatorname{Ham}(T')\ \cong\
 \operatorname{Ham}(T)\ \sqcup\ (\{1,2\}\times\mathcal A_t)
 \ \cong\ (\{0,1,2\}\times\operatorname{Ham}(T))
        \ \sqcup\ (\{1,2\}\times\mathcal M_t).
\]
The three disjoint cases are:
- \(v\) last: the word is an old Hamiltonian path followed by \(u,v\).
- \(v\to t\) and \(u\) immediately before \(v\): the word is \(Q,u,v,P\).
- \(v\to t\) and \(u\) last: the word is \(Q,v,P,u\).

They exhaust all words because the sole exits of \(u,v\) are respectively \(v,t\). The last two use every \((Q,P)\), not just the valid joins; the apparent bridge with a missing old arrow is exactly what the two extra vertices bypass. This refines the inherited scalar \(H'=3h+2M_t\), not just another numerical derivation of it. In the field-with-one-element lens use finite pointed sets: collapse the seam-valid pairs (and the basepoint) to form a quotient, whose nonbasepoint set is \(\mathcal M_t\). Wedge and smash implement the displayed disjoint unions and products. There is no literal finite field of cardinality one, or signed-object subtraction masquerading as a set of real Hamiltonian words.

**Returning seam state.** Write \(e_t\) for the number of old Hamiltonian paths ending at \(t\) and \(h_t=H(T-t)\). The three seam defects in the child are exactly
\[
 (M'_t,M'_u,M'_v)=(h+2M_t-h_t,\ h-e_t,\ 0).
\]
If a root has a sole exit to \(y\), its missing-seam pairs must have singleton second path at that root, and its defect is the number of paths ending at \(y\) in the deletion of the root. This gives \(M'_u=h-e_t\): delete \(u\), then to end at \(v\) one needs an old Hamiltonian word not ending at \(t\). It gives \(M'_v=0\): deleting \(v\) leaves \(u\) a sink, so no paths end at \(t\). For \(M'_t\), enumerate the appended suffix of a path starting at \(t\). If the suffix has no new vertices or just \(u\), the residual Hamiltonian word ends at \(v\) and connects to \(t\). If the suffix is \(v\) alone, it is allowed only after an old rooted path longer than the singleton; every residual word ends at \(u\), which is a failed join, giving \(|\mathcal A_t|-h_t\). If the suffix is \(u,v\), the remaining defect is \(M_t\) itself. These four cases give the formula. Monotonicity under induced enlargement, or the insertion of one vertex into any Hamiltonian path, gives \(h\ge h_t\), so **retaining the old root at least doubles the defect**. Switching to the new zero port keeps the multiplicative spine but does not give the two shifted digits. The \(u\) port is a candidate precisely when the old endpoint count \(e_t\) is within 1 or 2 of \(h\). This is the additional sidecar supplied by the cube/boundary viewpoint.

**A positive three-child row, and why it does not close automatically.** The order-four board with row masks \((8,1,3,6)\) has \(h=5\) and root defects \((0,1,4,2)\). Gluing at roots \(0,1,3\) therefore yields \(15,17,19\) using the same old induced board. Direct subset DP gives the entire child defect rows, in original order followed by \(u,v\):
\[
\begin{array}{c|rrrrrr}
15&4&25&48&30&4&0\\
17&16&4&44&38&3&0\\
19&24&33&54&8&4&0 .
\end{array}
\]
None of these particular children realizes another 1 or 2 at any root. Replay from the masks: append the two new masks \(1\ll(n+1),1\ll t\), add bits \(n,n+1\) to each old row except that row \(t\) gets only bit \(n\), and for each vertex compute \(M_t=\sum_{P:t\leadsto}H(T-V(P))-H(T)\) with \(H(\varnothing)=1\). This only excludes returning on these boards, not at these scalar heights.

An exact family of unit-defect inputs is the near-transitive tournament on \(a_0,\ldots,a_{m+1}\) with all arcs increasing except \(a_{m+1}\to a_0\), \(m\ge2\). It has \(h=2^m+1\): a path using the single reverse arc splits the \(m\) middle vertices into the increasing prefix/suffix, and one path uses none. The penultimate root \(a_m\) has sole exit to \(a_{m+1}\), and the deletion has exactly one path ending at \(a_{m+1}\) (the increasing path, since an ending path cannot use the reverse arc). Thus its overlap digit is \(3(2^m+1)+2\). For the defect-two family, inherit the Dec 1 construction at \(j=2\), with inputs \(6\cdot2^k+4\cdot3^k-1\). Distinct unbounded families do not imply general height coverage.

## 3. How the Zeckendorf/Ferrers analogy controls the inverse

In odd rank \(k=(h-1)/2\), the child rule is \(k'=3k+1+M_t\), so \(M_t=0,1,2\) are **bijective ternary** digits \(1,2,3\), not three integer-valued copies of the same state. Every \(k'>0\) has unique parent \(\lfloor(k'-1)/3\rfloor\), but only if the corresponding port exists. A sufficient proof scheme is a returning mark class realizing all \(k\in[K,3K]\), together with three children in that same class for each \(k\ge K\): the unique parent gives induction. The finite example above shows why present scalar seed banks cannot simply be substituted for that class.

By contrast the [old missing-count Ferrers board](zeckendorf_ferrers_ternary_double_carry_20261208/README.md) has columns \(u3^j\) at fixed odd \(3\)-unit \(u\), shortened by actual blocked initial heights. The ordinary triangle join moves vertically in this board; the two overlap digits cross columns and must preserve the sidecar. The [Zeckendorf three-legal-state face](three_plus_one_marked_boundary_transfer_20261208.md) is glued by its **shared bit**, giving the Fibonacci transfer matrix, not by multiplying three at each stage. Here the analogous failure is forgetting \(h_t,e_t,M_t\) and keeping \(h\). The two-axis mod-\(3^s\) Fibonacci lift in the Ferrers note supplies phase digits but not these lists of physical paths. The [pointed-monoid port distinction](ports_owners_f1_20261025/f1_bridge.md) is the right scope: forget counts only after retaining the typed seam and the rejected histories.

## 4. Square sums: exact ternary fibres, but a bad scale-nine boundary

**CITED baseline.** The unmarked existence statement is already known: [Gerbicz's announcement and construction entry](https://oeis.org/A090461/internal) gives Hamiltonian chains for all \(N\ge25\) and necklaces for all \(N\ge32\). Our [seed-preserving scale-49 theorem](seeded_eventual_cycle_theorem_20261019/SEEDED_INTERVAL_THEOREM.md) uses a more restrictive pair of paths at consecutive orders and an explicit boundary table. The new conjectural target is a **returning ternary port structure**, not plain existence.

Square-root scale three gives a natural **two-trit** lift. The affine path lift \(x_j\mapsto 9x_j+(-1)^jc\), \(-4\le c\le4\), scales every internal sum by \(3^2\); the nine offsets are \(c=3s+t\) for \(s,t\in\{-1,0,1\}\). Literal value scale three would multiply a nonzero square by 3 and is impossible in this architecture. For a path through \([1,n]\), the nine lifted paths partition \([5,9n+4]\): for each original label, its nine representatives are its full consecutive nine-slot interval. This is exact interior coverage for every \(n\) with such a path, without assuming that the ends can be glued.

There is a sharper graph statement. Write \(x=9a+r\), \(1\le a\le n,\ -4\le r\le4\). Restrict first to edges whose square root is divisible by 3. Exactly the opposite residue fibres \(r,-r\) interact, and one needs \(a+b\) a square. The \(r=0\) fibre is \(G_n\), while each of the four nonzero fibre pairs is the bipartite double cover of \(G_n\), with additional vertical edges \((a,r)\sim(a,-r)\) exactly when \(2a\) is square. Thus if an endpoint \(a\) of the input path is \(2k^2\), both lifts on that fibre pair can be stitched at \(a\); with this guard at both endpoints they close into a cycle for \(n\ge2\). The other square edges have a finite exact residue interface: for a nonzero root residue \(u\bmod9\) solving \(u^2\equiv r+s\bmod9\), they have \(a+b=9t^2+2ut+(u^2-r-s)/9\), with root \(9t+u\). Those other edges and the small labels are what the global construction must use. The residue interface does not create a closed three-choice graph on its own.

**Specific no-go for the obvious scale-49 → scale-9 substitution.** Keep the inherited B nice-pair interface: start \(1,3\), end at 8 on even lengths and 10 on odd lengths. On \(N=9n+d\) with \(4\le d\le12\), the \(c\)-block must choose the long input iff \(9+(-1)^{n+1}c\le d\), exactly as in the scale-49 coverage proof. Outside the nine blocks are singleton labels \(1,2,3,4\). Even allowing any subset of the blocks to cut its prefix \(1-3\), the only boundary values available are contained in
\[
 [1,13]\ \cup[23,31]\ \cup[68,76]\ \cup[86,94].
\]
If \(c=4\) has odd chosen length, its terminal port is 86. Its potential square partners up to 94 are \(14,35,58,83\) (from sums \(100,121,144,169\)); none is available. It cannot be the prescribed endpoint 8 or 10. This blocks every residue for odd \(n\), and all except \(d=4\) for even \(n\). The all-long next member at \(d=13\) for odd \(n\) reduces to the same all-even geometry as the exception. The all-even geometry also fails with these interfaces: exhaust the 512 prefix-cut sets and their reversible-atom orderings below. The obstruction concerns the old endpoint/prefix data only, not scale 9 with other ports or the actual graph's Hamiltonicity.

```python
from functools import lru_cache
from math import isqrt

def can_glue(split):
    # A singleton is (v,v); other atoms may be reversed.
    A = [(v, v) for v in range(1, 5)]
    for i,c in enumerate(range(-4, 5)):
        s, t = 9-c, 72+c
        if split >> i & 1:
            A += [(s,s), (27+c,t)]
        else:
            A += [(s,t)]
    full = (1 << len(A)) - 1
    @lru_cache(None)
    def extend(used, tip):
        if used == full:
            return tip == 8
        for i, (a,b) in enumerate(A):
            if used >> i & 1:
                continue
            for x,y in {(a,b), (b,a)}:
                z = tip+x
                if isqrt(z)**2 == z and extend(used | (1 << i), y):
                    return True
        return False
    return extend(0b0101, 3)  # fixed initial 1,3

assert not any(can_glue(s) for s in range(1 << 9))
```

**Cheapest repair target.** Expose an interior port of original label \(2,4,6\) or \(9\) in the required fibre to reach one of \(14,35,58,83\); larger ports are also allowed if added to the interface. For example the old protected edge \(2\!-\!7\) with 2 odd and 7 even, if arranged in offset 4, would expose 14 and 67, so \(86\!-\!14\) is legal. The direction must be 2 then 7: in the reverse order, 86–14 closes the detached tail rather than joining the pieces. Even with the correct direction and all the old prefix cuts, this one extra cut cannot suffice. Its new 67 boundary has no square partner in the old endpoint bands, and its only newly available partner 14 is already used by 86. A second local test is to protect 4–12 with 4 odd and 12 even in offset 3. This exposes 33 and 111, giving the next candidate contacts 67–33 (sum 100) and 111–10 (sum 121). These are exact ports to search, not a complete glue word; segment order can still forbid them. The proper conditional conjecture is a finite enlarged nice-pair interface, with such marked interior cuts and all nine paired transitions, plus a base interval. Test closure and common positional parity on both words, not just each word separately. The 23/25 switch microcosm supplies the idea of the forbidden joint request; it does not supply the enlarged tables.

**Shared obstruction and next test.** In both families the seam-valid histories have to match *and return*. The tournament quotient records exactly the rejected two-path histories, with an endpoint formula telling how the next seam sees them. In the square-sum lift the missing interface appears as an isolated port while all vertices are already present exactly once. This distinguishes existence, a finite palette of local moves, and a recursively closed marked palette.
