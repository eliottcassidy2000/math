# Magic squares of squares: a survey by what the projections forget

Scope: distinct positive entries in a 3×3 magic square of integer squares. Rational squares are equivalent after clearing one common denominator. Square-*sum* Hamilton paths, magic squares with a square total, and arrays with unequal square line totals are separate objects. [Rome and Yamagishi](https://link.springer.com/article/10.1007/s40993-025-00671-5) settle the existence question for every order ≥4 by a circle-method/rank argument; that is not a solution at order 3. [Auel and Singer](https://arxiv.org/abs/2609.09351), [Bremner](https://matwbn.icm.edu.pl/ksiazki/aa/aa88/aa8837.pdf), [Cain](https://arxiv.org/abs/1908.03236), and [Woll](https://arxiv.org/abs/1809.03067) give distinct starting points, not interchangeable implications.

## How I searched

The [machine-readable search ledger](search-ledger.json) records the returned paths, including overlaps and copies. Passes: (1) direct names/near-magic variants; (2) squareclass, Gaussian, elliptic, and congruent charts; (3) references and frozen reviews; (4) carrier, path, Pollock and Pell crossovers; (5) exceptional loci, pencil/genus and splicing; (6) adversarial terms (root cover, quotients, marked ranks, pinned Faltings, mixed/endpoint and Fourier). Returned paths count discovery, not independent results or a reading claim. I read the synthesis or proof for the evidence below and followed links between earlier and later waves. The last passes did not add another established *magic-square mechanism family* to this map; they supplied sharper questions and references. This is saturation of this bounded archive search, not a claim about deleted history, other branches, or all mathematics. The older [square-sum archive](../square_sum_archive_stability_20261102/CATALOG.md) already indexes 936 tracked matches, of which 241 are direct noncopy files under its broader scope. Do not add its totals to this run's.

| Lens | What the archive actually buys | Missing coordinate or false splice |
|---|---|---|
| [S07–S12 rediscovered in Session57](../session57_square_sum_magic_paths_20261025/inheritance/CONNECTION_BOARD.md) | Center plus two offsets; Gaussian/Pythagorean petals; fixed-center and fixed-gap charts | A square-root witness at every address, not only an AP or the correct center |
| [Session55: Parker, no-wrap, CRT and carry](../session55_parker_fields_integer_lifts_20261025/SYNTHESIS.md) | Rank-three integral magic lattice; the six-coordinate root-carry equation; distinctness via named collision partitions | Modulo 59 there is a positive no-wrap magic array totaling 48, with only two actual square entries |
| [Session56: LCA and overlapping queries](../session56_rmq_lca_connections_20261025/README.md) | Component provenance and synchronized collision masks | Idempotence of a chosen mask does not imply idempotence of a family of possible choices; duplicating a CRT leaf fabricates witnesses |
| [Session57: graph and biclique carriers](../session57_square_sum_magic_paths_20261025/SYNTHESIS.md) | Fixed-total triple hypergraph; eight synchronized length-three paths; decorated K4,4 and AP-K3,3; two-path frame; fixed-gap elliptic transpose | Bare K4,4 exists and can fail both balances; a triangle of the pair shadow can use three different third entries; neither integer edges nor pair magnitudes encode the decoration |
| [Session57: geometry and corrected quartic](../session57_square_sum_magic_paths_20261025/square-matrix-geometry/geometry.md) | Complete intersection over the additive-matrix base; the decorated slice is the six-quadric surface | Nonzero and nine-distinct open conditions survive the geometric construction; degree is not point existence |
| [Session58: overlapping hourglasses](../session58_hourglass_complement_geometry_20261025/README.md) | Five labelled shared cells; compatible root covers form a fiber product and have a coupled fiber sum | Marginal counts cannot be multiplied without identifying the five cells and their compatible root data |
| [Session59: field-with-one-element graph model](../session59_f1_geometry_and_information_20261025/graph-magic-degeneration/RESULT.md) | The spanning-forest potential lattice and its multiplicative/additive degeneration | This straightens the incidence constraints, not the squaring map |
| [Session60: branch cube, K3, higher root surfaces](../session60_six_seven_geometry_20261025/SYNTHESIS.md) · [branch-cube proof](../six_seven_gale_cube_20261025/BRANCH_CUBE_AND_DOUBLE_COVER.md) | Deck-character decomposition and explicit lower-root quotients; three-dimensional base linear forms versus projected branch arrangements | Branch collisions, root signs and component fields are indispensable; a coordinate flip is not two independent flips |
| [Session143: cubic moment and octonions](../session143_magic_square_cyclic_bridges_20261103/SYNTHESIS_CHECKPOINT2.md) | Quadratic centered-moment obstruction; full degree-three assignment test; signed lift of the half-turn | Norm and opposite-pair conditions can hold while outer sums fail; arbitrary octonion XOR moves do not preserve the magic incidence |
| [Session143 Frobenius](../session143_frobenius_magic_followup_20261103/README.md) · [Session145 decimal clock](../session145_endpoint_fence_ramsey_20261103/portfolio/magic_frequency/PROOF.md) | Frobenius power-cube trace t³−15t over F5 produces a different magic arrangement; the nine-state decimal clock encodes C9→C3 | Symmetric cube differs; fixed placement cannot be magic in both stages; only one extension count is a square |
| [Nov. 17: physical tournament magic grid](../chanpak_magic_balance_20261117/SQUARE_PHASE.md) | Two additive offsets survive the marked continuation; specified finite square-residue precision can be arbitrary in the stated coprime bank | At high return height the square gaps overtake the fixed window: at most one of the nine exact counts can be square |
| [Petersen/golden and the 5-adic board](../petersen_golden_seams_20261203/MAGIC.md) | At primitive t=v5(center root)>0 the sole unit axis is present mod 5; allowed valuation of the other splits the three Latin symbols into nine at a known precision | Arbitrary-depth local solutions do not make a positive rational board |
| [Dec. 5 pinned 29 seam](../magic_square_odd_ranks_and_pinned_29_seam_20261205/README.md) | The signed rational 3-cycle roots −7,−1,5 produce 1,25,49; six linear residuals in either orientation, and a restricted modular center bound | A large lower bound is not nonexistence; keep both seam types and positivity |
| [Square-sum 3–4–5, Pollock edits](../square345_pollock_20261203/README.md) · [flank histories](../chanpak_odd_square_spines_20261122/CYCLE-INVERSE.md) | Separate birth/retained-edge projections; actual directed five-cycle in the physical edit; compatible progression and an exact candidate height | A graph route, compatible congruences, or a candidate height is not the final integer witness |

## New consequence: a pinned positive AP has only finitely many fillings up to scale

In the standard grid the offsets from the square center m are 0,±a,±b,±(a+b),±(a−b). Pin one center line to (m−d,m,m+d) with 0<d<m and all three entries rational squares. The two geometric cases are an axis (a=d) or a diagonal offset (a+b=d), up to signs and exchanging a,b. Normalize m,d once, so common square scaling is not an extra free variable.

* Axis: put t=b. The six unsupplied squares are m−d±t, m±t, m+d±t.
* Diagonal: put a=d/2+t, b=d/2−t. They are m−d/2±t, m+d/2±t, m±2t.

In both cases record the three packets (u_i,v_i) with u_i²=q_i+λ_i t and v_i²=q_i−λ_i t; q_i>0, λ_i>0. The six linear branch zeros ±q_i/λ_i are distinct: in the diagonal chart, m/2<m−d/2<m+d/2. Positivity and distinctness are additional open conditions. This is a specialization of the inherited square-root-cover geometry, along the actual pinned seam, not a replacement for the full surface.

For r of the packets, the 2r linear forms have linearly independent squareclasses over Qbar(t) by valuation at their individual zeros. The smooth projective connected cover of the t-line has degree 2^(2r). At each zero inertia has order two, and at infinity all linear forms have the same local odd-valuation class, again giving inertia order two (one shared place, not 2r more). Riemann–Hurwitz gives

    2g−2 = −2·2^(2r) + (2r+1)·2^(2r−1).
    r = 1,2,3 gives g = 0,5,49.

By Faltings, **each fixed positive center AP, including (1,25,49), has only finitely many rational completions even allowing both seam types, modulo common square scale**. This does not compute them or give a uniform bound as the AP varies. Compare [Lawrence–Venkatesh's proof of the Mordell conjecture](https://arxiv.org/abs/1807.02721). Varying the AP varies the curve, so no global finite census follows.

## Reorder the test: norms first, then restore exactly three squareclasses

Instead of trying to choose six square roots at once, choose t and z_i=u_iv_i. The three norm equations are

    z_i²=q_i²−λ_i²t².

Their joint curve has genus 5: degree 8, six simple order-two branch places, and unramified infinity. It is not the genus-49 covering curve. The lost coordinates are exactly the three squareclasses [q_i+λ_i t] in Q*/Q*². Away from zero, a rational point of the norm curve lifts iff all three classes are trivial, since the product already has a root. Restore v_i=z_i/u_i. This is a necessary-and-sufficient arithmetic splice test, not a numerical approximation. For actual positive squares zero is already excluded.

More tests are available on quotient curves: for each nonempty subset S of the six labelled forms, use w_S²=∏_{j∈S}L_j(t). The sign-character decomposition of holomorphic differentials gives 35 genus-one factors (subsets of size 3 or 4) and seven genus-two factors (size 5 or 6), total 49. Indeed each character eigenspace is pulled back from its order-two quotient; the invariant part from P¹ is zero. These quotients permit rank and local screens before lifting, but a single passing quotient isn't a global witness.

Exact hostile controls over F31, all nine addresses nonzero and distinct, with λ_i=1:
- q=(25,1,8), t=11: both outside packets (5,14) and (19,28) are squares, while (12,21) fails the central packet. The two chosen endpoints did not choose the splice.
- q=(28,1,5), t=10: packets (7,18),(11,22),(15,26). Every product is square, but only the first packet consists of squares. Even observing all three pair norms doesn't lift.

The change in viewpoint is to stop optimizing separately projected quantities. Linear balance is already solved by choosing (m,d,t). The residual problem is one shared parameter with labelled lift data, so it becomes clear which part can be tested and which part needs a genuine witness.
