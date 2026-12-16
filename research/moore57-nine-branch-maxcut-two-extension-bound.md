# The 50-defect Moore cut: seven profiles and at most two extensions

**Conditional result.** Suppose a diameter-two degree-57 Moore graph exists. At any root, fix any eight branches and a binary coloring of their 448 leaves. Among the 49 choices of a ninth branch, **at most two** admit an extension with only 50 monochromatic edges in the nine-branch leaf graph. In addition, a 50-defect coloring has one of seven branch-size profiles and at most four exceptional sites in its residual. Attainability and existence remain open.

Inputs: [archived nine-branch lower bound and small-graph controls](../05-knowledge/results/chanpak_midpoint61_latin_20261125/LATIN-CYCLES.md), [centered transport projection](../05-knowledge/results/moore57_metagraph_seams_20261124/moore-tournament-holonomy.md), and the [fixed-port atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md). The matching chart is also studied in [Smith–Montemanni, cyclic derangements](https://www.mdpi.com/2075-1680/15/5/332). Unlike the archived count of disconnected eight-branch extensions of a seven-branch core, this count is about low-frustration **nine-branch** extensions of one fixed **coloring**.

## Nine branches: classify the branch sums at 50

Let A be full adjacency, so A²+A=56I+J. Let w be ±1 on the selected leaves and zero elsewhere. Write s_i for the sum of signs in branch i, T=Σs_i, d_x for the internal monochromatic degree, and g_y for the sum of signs at the neighbors of an omitted leaf y. At nine branches the identity for N=A+8I is

    ||Nw||² = 15<w,Nw> + T² = 60e + T²,

where e is the number of monochromatic edges. The selected leaves contribute 4Σd_x², the heads contribute Σs_i², and the 2688 omitted leaves contribute Σg_y², with g_y odd. The root contributes zero. Thus

    4Σ d_x(d_x−1) + Σ (g_y²−1) = 52e + T² − Σs_i² − 2688.    (1)

The archived bound is e≥50. Since 4T=e_+−e_−, at e=50 we have |T|≤12; (1) and Σs_i²≥2|T| exclude |T|≤10 (T is even). Reverse colors if necessary, so T=12 and e_+=49, e_−=1. Put a_i=s_i/2. Necessarily Σ a_i=6 and Q=Σ a_i²≤14. In the matching ij, the plus-edge count minus the minus-edge count is a_i+a_j. Consequently D=Σ_{i<j} max(0,−a_i−a_j)≤1.

These conditions leave exactly the following sorted profiles, writing repeated entries in exponent notation:

| Profile | Q | Exceptional-site budget (7−Q/2) |
|---|---:|---:|
| −1,0,1^7 | 8 | 3 |
| 0^6,1,2,3 | 14 | 0 |
| 0^6,2^3 | 12 | 1 |
| 0^5,1^3,3 | 12 | 1 |
| 0^5,1²,2² | 10 | 2 |
| 0^4,1^4,2 | 8 | 3 |
| 0^3,1^6 | 6 | 4 |

Indeed Q≤14 forces |a_i|≤3; a_i≤−2 would force at least seven other coordinates ≥2 by D≤1. Two negatives would also violate D≤1. A single −1 requires at most one zero and sum 6 then fixes the profile. With no negatives, partition 6 into parts ≤3 of square sum ≤14. The final column counts sites with d_x≥2 or |g_y|≥3: each costs at least eight in (1), whose right side is 56−4Q. In particular the maximum is **four**. At the Q=14 profile all 50 monochromatic edges are vertex-disjoint, and every omitted leaf has a 5:4 split of colors among its neighbors. The one minor-color edge in the negative-entry profile necessarily joins the −1 and 0 branches.

## A fixed eight-branch coloring cannot have three 50-defect extensions

Let b be its monochromatic edge count, U its total sign sum. The same quadratic identity now gives

    Σ_{all omitted leaves} g_y²
      = 6272+44b+U²−Σ_{i in core}s_i²−4Σ_{x in core} d_x(d_x−1)
      ≤ 6272+44b+U².

In fact the residual at a core leaf is w_x(1+2d_x), while <w,Nw>=448+4b. If any ninth branch attains 50, the classified range −1≤a_j≤3 and T=12 give 6≤U≤14 after reversal (so U²≤196 in either orientation).

For a proposed ninth branch j the best possible sign choices add (448−Σ_{y in j}|g_y|)/2 monochromatic edges: each new leaf chooses the opposite of its local majority. Hence e=50 requires Σ_{y in j}|g_y|≥348+2b. Each g_y is even, so g_y²≥14|g_y|−48, by (|g_y|−6)(|g_y|−8)≥0. Therefore j spends at least 2184+28b of the common squared budget. Three such branches spend at least 6552+84b, strictly exceeding 6468+44b. This uses the actual common eight-branch coloring, not three independently chosen minima.

**Next test:** require the 5:4 reads in the Q=14 profile to be satisfied simultaneously with the unique direct-or-two-step routes between labeled leaves. Separate variance bounds cannot enforce those incidences.
