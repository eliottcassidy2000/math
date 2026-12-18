# Sharp 4/3 height for a reversible Petersen pentagon

Let A4 = {x in Z^5 : sum x_i=0}. Label the ten Petersen vertices by the unordered pairs of the five K5 labels. The ordinary degree-two pentagon is a Hamilton cycle H in K5. Its complement is another Hamilton cycle; in the disjointness graph the two five-edge shores are also pentagons, with a matching between them. Each shore writes the five adjacent sums x_i+x_j along its chosen K5 cycle. Output labels are the five named edges on that shore. The input hyperplane mark is essential.

**Exact adaptive height.** With ||x||=max |x_i|, some shore always writes with norm at most (4/3)||x||, and this uniform bound is sharp. The optimal worst-case *terminal* stretch over r successive shores, with each move allowed to depend on the current labels and values, is 4/3 for odd r and 1 for positive even r. The optimal worst-case peak stretch through any positive depth is 4/3. These bounds are for this five-slot state and should not be conflated with the earlier 75-edge spherical register.

## The upper bound and the exact inverse

Cross-sign edges, taking zero on either side, have magnitude at most M=||x||. If there are four entries on one weak-sign shore, and only one nonzero entry of the opposite sign (or no entries at all), every pair is safe: the total magnitude of the four entries is bounded by M. Otherwise choose a split of weak-sign shores of size three and two (zero can lie on either side; the all-zero case is immediate). In the majority shore let the magnitudes be u≤v≤w. Their sum is at most 2M so u+v≤(2/3)(u+v+w)≤4M/3. A cycle can use just the majority edge between u,v and otherwise alternate: take the edge u-v, then minority A, majority w, minority B, then return to u. No other same-sign edge is needed.

Write y_i=x_i+x_{i+1} with indices modulo five, using the cyclic labeling of the first shore. The second shore using the edges {i+1,i+3} in the y-labels writes

    y_(i+1)+y_(i+3) = -x_i.

Those five edges form a cycle, so one legal next step returns the entire marked state up to a global sign, with no division and no loss of torsion. This good-cycle/reverse-cycle pair can be reused. It proves both the terminal and peak upper bounds.

## Lower bounds at every depth

Start from (-3,-3,2,2,2), norm 3. All entries are 2 mod 5. Every possible move doubles the common residue mod 5 and preserves sum zero, regardless of any relabeling or adaptive choices. After odd depth the residue is 1 or -1, so norm <4 would force all five entries equal to the same nonzero signed unit, a contradiction. After even depth the residue is 2 or -2, so norm <3 gives the same contradiction with signed 2. The extremizer and obstruction do not use a fixed bank of cycles. Real height can be read continuously for the upper bound; the sharp lower bound uses a discrete common residue that geometry alone does not see.

## Transfer to marked Pollock moments

Write p_k(x)=sum x_i^k. Summing over *both* pentagons, i.e. all ten K5 edges, gives

    sum_edges (x_i+x_j)^2 = 3 p_2(x),
    sum_edges (x_i+x_j)^3 = p_3(x).

In general the coefficients on the zero-sum slice of K_n are n-2 and n-4, by expanding and using sum_{j≠i}x_j=-x_i. Hence the cubic is annihilated at K4 and recovers with coefficient exactly one at K5. This is an exact n=4 to n=5 dictionary, not a proof that one variable in every five-slot Pollock representation can be lowered. A single pentagon is sufficient for reversible readout and for the 4/3 height bound; both are needed for the displayed all-edges moment identity as stated. In a shared height box, a switch to the other pentagon can therefore add analytic information even though no information was lost at the level of the state.

For any cubic P and any zero-sum x,z with p_2(x)=p_2(z), expansion around t gives an actual positive-index identity once t is large enough:

    sum_edges P(t+x_i+x_j) + sum_i P(t+z_i)
       = sum_edges P(t+z_i+z_j) + sum_i P(t+x_i).

The quadratic and affine terms cancel and the marked cubic survives on both sides identically. Take z=-x and x=(1,3,9,27,-40); the 15 absolute offsets (five vertices, ten pairs) are all positive and distinct. Thus for t>=41 this produces both sides with fifteen distinct positive indices and the two sides disjoint, for every Pollock cubic, without CRT or repeated indices. It is a family of switches, not coverage by a bounded conjectural number of summands. The subset avoidance paper's reflection across a target is an instructive parallel: here reflection cancels selected moments exactly, but its extremal monoid theorem does not itself give positive fixed-slot coverage.

Archive origins: [Petersen pentagon Pollock/Fibonacci transport](https://github.com/eliottcassidy2000/abstract-structures/commit/f9ed3aadd08a9f817d0ddddc12eff20b3a16345c), [K5 cycle readout](https://github.com/eliottcassidy2000/abstract-structures/commit/ac0a4b75b674ef9daba68b62278b9787ef5cb5b5), [marked Petersen pairing planes](https://github.com/eliottcassidy2000/math/commit/e933cc67a7166df4be856a8071aeac3ecebb60f8), and [Zhuang–Li–Cai–Yang, §4.1](https://arxiv.org/html/2612.28414v1#S4.SS1) for reflection in subset avoidance.
