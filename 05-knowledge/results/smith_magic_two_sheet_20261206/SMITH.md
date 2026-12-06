# The Smith diagram needs two sheets

**Scope.** A magic square here means nine distinct positive square integers in a 3×3 array, all eight line sums equal. The existence problem remains open. A Brooks–Smith–Stone–Tutte squared rectangle is a different object: a square tile's **side** is its edge current, Kirchhoff conservation matches joint widths, and unit resistance also identifies current with voltage drop. A magic line sums **areas**; no theorem turns its entries into a tiling. See the [original Smith-diagram paper](https://doi.org/10.1215/s0012-7094-40-00718-9), [Auel–Singer on the six-quadric surface](https://arxiv.org/abs/2609.09351), and [Rome–Yamagishi for all orders ≥4](https://link.springer.com/article/10.1007/s40993-025-00671-5).

Inherited leads: the repo's [Smith staircase](../../../07-reflections/smith-diagrams-square-the-staircase-the-tutte-nexus-and-the-harmonic-aspect-ratio-kps-S128c7.md), the [corrected Lonely Runner deck analogy](../../../07-reflections/the-deck-is-a-smith-diagram-opus-S300.md), [split magic-lattice carries](../session55_parker_fields_integer_lifts_20261025/carry-lattice/PROOF.md), [overlapping hourglasses](../session58_hourglass_complement_geometry_20261025/README.md), [five-adic splitting](../petersen_golden_seams_20261203/MAGIC.md), and the [pinned-line genus-49 theorem](../magic_square_marked_splice_20261206/SURVEY.md). The deck note is used with its explicit KCL correction, not as an independent conservation theorem.

## 1. The exact obstruction is U₂,₄, not a claim about tilings

Write the center as m and the four signed offsets as a,b,c=a+b,d=a−b. The nine entries are m and m±each offset, arranged as in the inherited Lo Shu chart. The four terminal functionals a,b,c,d are pairwise nonproportional over Q in a space of rank two. Thus their column matroid is U₂,₄: every pair is a basis. This matroid is not binary, since the plane over F₂ has only three nonzero directions. Modulo 2 it is specifically c and d that coalesce.

There is **no ordinary oriented graph whose unrestricted conservation flows project to precisely these four terminal currents**. This even rules out adding hidden ordinary wires, allowing arbitrary real/rational currents on those wires, and then forgetting them. Proof: contracting all the unobserved edges yields exactly the projected flow space. Conservation within each contracted component is necessary by adding the vertex equations, and sufficient by routing the remaining zero-sum imbalance along a spanning tree of each component. A fundamental-circuit basis of a graph yields a totally unimodular representation of the flow coordinate matroid: its projection is cographic and hence binary. For a direct rank-two proof, choose two cotree edges as basis, and route the respective fundamental circulations. If their paths overlap, they overlap along a single tree path and have constant relative orientation there; the only possible shared edge direction is therefore one of a+b and a−b, never both. This last argument also allows loops, multiple edges and disconnected graphs.

The conclusion concerns a literal coordinate projection of a pure flow space, not an arbitrary linear readout, constrained circuit, imposed source equation, or set of nine lengths in a dissection. On the full nine-cell lattice the prior six-residual map is split over Z. The index-two defect here belongs to **choosing c,d alone as ports**: their attainable integer pairs satisfy c≡d mod 2, and recovery divides c±d by 2. It is not torsion in the prior six linear carry constraints.

## 2. A planar marked double cover fixes the diagram

Use the following four rim and four spoke edges; write an oriented signed current (negative means reverse current):

| orbit | edge and current on one sheet | partner edge and current |
|---|---|---|
| a | V−→U+: a | V+→U−: −a |
| b | V+→U+: b | V−→U−: −b |
| c | U+→G: c | U−→G: −c |
| d | V+→G: d | V−→G: −d |

The underlying graph is a planar four-rim wheel (rim U+,V+,U−,V−, and hub G). Switching both sheet labels fixes G. In the anti-invariant flows the two remaining independent conservation equations are exactly a+b−c=0 and a−b−d=0, at U+ and V+. The negative vertices' equations are their reverses; the hub balances automatically. This is a bijection over the integers, not just a visual analogy. In the invariant sheet sector the two parallel contacts cannot read the same sign difference.

Indeed the signed incidence matrix on the four marked variables is

    B = [1  1 −1  0]
        [1 −1  0 −1].

Its two-port quadratic response B diag(g_a,g_b,g_c,g_d) Bᵀ has diagonal (g_a+g_b+g_c, g_a+g_b+g_d) and off-diagonal **g_a−g_b**. At equal couplings the off-diagonal vanishes, without either wire vanishing. This is the earlier marked-half-line cancellation in a magic-specific graph. Equal weights yield 3I; the two integral kernel generators (1,0,1,1) and (0,1,1,−1) are orthogonal of squared lengths three. Do not interpret every anti-invariant flow as an undriven unit-resistor solution: this is a Kirchhoff model, and an electrical realization additionally needs specified sources or electromotive forces.

An exact solver specification survives: for center e², put a signed offset on each of the four orbits only if e²±offset are genuine squares. Require conservation, positivity and distinct absolute nonzero offsets. Then unfold the four opposite pairs to obtain exactly the magic board. Conversely every board supplies a flow. The old arithmetic difficulty has not disappeared; ordinary wiring just cannot encode it on its own.

## 3. Arithmetic guardrails

An odd prime p dividing the center root e must split in Z[i] for a primitive board, and at most one of a,b,c,d can vanish mod p. Non-splitting would force both roots in every opposite pair to be divisible by p, since their squares sum to 2e². Two vanishing offsets force all four to vanish because every 2×2 port minor is ±1 or ±2. This contradicts primitivity of the roots. Thus the four-port graph makes the "at least three p-unit offsets" rule immediate.

Using this circuit with Gaussian packets recovers the published-in-notes size balance P²<3M² for e=PM, P=p^k with gcd(P,M)=1. A three-unit circuit forces a sum of three oriented Gaussian squares of modulus M², with coefficient absolute values (1,1,1) or (2,1,1), to lie in the one-dimensional lattice Z·bar(π)^(4k). Halve the weighted circuit before taking its norm. It is nonzero: three unit vectors summing to zero require a cube root of unity in Q(i); a 2-versus-1+1 equality forces coincident absolute directions. This is a recovery of the [external block-balance argument](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/block-balance.md), not a new prime bound. The same source already compares both circuits and proves P<M when all four offsets are p-units. [MagicNumbers' reconstruction](https://labs.ofertiber.com/magic-square/research) reports the two-prime exclusion and further restrictions, with their stated audit scope. Those results leave the global existence problem open. The new move here is to use the sheet symmetry to descend the **pinned arithmetic problem** rather than re-prove the prime filters.
