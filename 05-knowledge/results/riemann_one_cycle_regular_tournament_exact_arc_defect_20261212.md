# Exact regular tournament defect for one moving cycle and fixed sites

Let P rotate one cycle of length L≥2 and fix f other vertices, with L+f odd. Defect is the number of unordered pairs whose orientation disagrees with its image under P, minimized over regular tournaments on these fixed labeled sites. Put

    r = min(floor(f/2), max(0,f−L)),  q = f−2r.

**The exact minimum is 2q plus 1 if L is even, and 2q if L is odd.** This supplements the [unrestricted even-cycle defect](https://github.com/eliottcassidy2000/math/commit/288f4f47f52c5fd29f25e0eeb3609ea9d220c10f) and [specific regular marked elliptic clocks](./littlewood_regular_tournament_arc_price_elliptic107_20261212.md): there is only one moving cycle here, not the full elliptic action.

## Lower bound

A fixed vertex is extreme if it beats all or loses to all L moving vertices, and partial otherwise. Along the moving cycle a partial vertex specifies a nonconstant cyclic binary word, witnessing at least two orientation discrepancies. Different fixed vertices use disjoint pair orbits. If L is even there is additionally at least one internal defect on the antipodal pair orbit, since returning to the same unordered pair swaps its endpoints.

Give each fixed vertex its signed degree inside the fixed-vertex subtournament. By total regularity, extreme vertices have signed degrees ±L there. A class of s extreme vertices of one sign thus has total absolute signed degree sL; across its cut only s(f−s) arcs are available. Therefore each sign class has at most max(0,f−L) vertices. If L is even, at least one fixed vertex must be partial: otherwise the moving vertices all receive the same cross-degree, which would force a regular tournament on an even number of moving vertices. The number of partial vertices is therefore at least q above (q incorporates the odd parity of f if L is even). For odd L the same bound follows from both sign-class bounds and nonnegativity.

## Attainment via a fixed-site matching

Designate r fixed vertices of each extreme sign. Seek signed internal fixed-site degrees +L and −L on them.

* If L is even, f is odd; give the remaining q sites signed degree zero.
* If L is odd, f is even; give half of the remaining q sites signed degree +1 and half −1.

These degree lists are realizable. For any size s≤floor(f/2), the largest absolute sum over s sites is obtained from the top absolute signs of the same sign. For s≤r it is Ls≤s(f−s). When s≥r it is at most Lr+(s−r). At s=r that is at most r(f−r); from r up to floor(f/2), s(f−s) increases by at least 1 per step. Larger subsets follow by complement. The total signed sum is zero and all signed degrees have parity f−1. To see these cut inequalities suffice, convert the signed degrees into requested outdegrees (f−1+w_i)/2 and match each unordered edge to a winning endpoint, using that many slots at each vertex. Hall's condition follows because the demand on any s vertices is at least binom(s,2). If f=0 use the empty fixed chart.

Each extreme site now orients its whole moving row the way dictated by balance. Among the partial rows:

* For L odd, pair complementary rows. In one row a contiguous interval of (L−1)/2 moving sites is beaten; the opposite row beats its complement. Thus each pair supplies exactly one win to every moving vertex and each row costs two. The moving-cycle carousel is itself regular and invariant.
* For L even, each partial row beats one of the two contiguous half-intervals. Take one more row beating the first half than beating the second. Inside the moving cycle orient all forward differences 1,…,L/2−1, and orient the antipodal pairs from the first half to the second. The first half has one more internal win and exactly one fewer cross win. This restores the common outdegree. The antipodal orbit costs one and all shorter internal pair orbits are invariant.

Thus the upper bound matches each term of the lower bound.

## Worked edges

* One 27-cycle plus two fixed sites costs 4. Plus 28 fixed sites costs 52. Plus 54 fixed sites costs zero, exactly the [odd regular-padding threshold](./riemann_two_length_odd_clocks_sharp_regular_padding_20261212.md).
* One 26-cycle plus 27 fixed sites costs 51: at least 25 partial rows and one antipodal seam. With 51 fixed sites the price falls to 3. With just one fixed site the price is also 3, for a different reason: only one row is present.
* A transposition plus one fixed site costs 3, as it reverses the entire directed triangle. With three fixed sites a pair of extremes can already absorb the degree imbalance and the cost remains 3.

Independent check: exhaust the labeled regular tournaments on 3,5,7 vertices (2,24,2640); the optimum lists in increasing moving length starting at 2 are (3,0), (3,4,3,0), and (3,4,7,4,3,0) respectively.

Archive routes: the two-length padding cut bound (count extremes rather than all arcs), the odd-cycle binary necklaces (nonconstant rows incur two transitions), and the ordered matching seam (a cut certificate has an explicit Hall construction). No minimax assertion about several shifts or two moving cycles follows from this calculation.
