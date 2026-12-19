# Whole loss-capped graph connectivity on a cactus

This extends the [endpoint width law for cactus support](https://github.com/eliottcassidy2000/math/blob/fcaec2eef41071a87fe2d5d14a0e3187691b2580/research/cauchy-wired-repair-girth-and-cactus-width.md), and contrasts [the whole-graph result for two balanced complete rows](https://github.com/eliottcassidy2000/math/blob/67a9cc5c70c416bff7b9b35bb1a93a3c6f30cc3c/research/moonshine-balanced-two-row-entire-loss-graph-width.md). Uniform column margins P=p^a, row margins divisible by P, and cap L. Width is maximum change in any single cell per batch.

Let the k switchable cycles have lengths 2l_i. After the forced block split their occupancies x_i vary independently over [0,P] in the integer lattice, and their charges are l_i d_i, where d_i=0 at 0 and P and d_i=a-v_p(x_i) elsewhere. Remaining blocks are constant. Indeed the normalized margins admit integral fillings by integral transportation, so there is a zero state. From such a state a nonconstant cycle block has a signed cycle direction with steps bounded by 0 and P, hence its feasible interval has length exactly P (each bound is an integer multiple of P). Any shared leg allocates all its margin to just one block.

## Exact width test for different lengths

For b in 1,...,a, at width q=p^(a-b), the entire cap-L graph is connected iff both tests pass:

1. l_i b <= L for every switchable cycle i.
2. There is no integer vector d in [0,b-1]^k other than zero with S=sum_i l_i d_i <= L and
       S+l_i(b-d_i)>L for every i with d_i>0.

Width P always connects by reducing any fractional occupancy to an endpoint before flipping endpoint states. If no cycle varies, the graph is a singleton. Otherwise the exact threshold is the smallest q passing the two tests, including b=0 for width P. No intermediate non-power-of-p width can improve it: if B is at least q but less than p q, exactly the same upper construction for q works, and an increment moving a coarse coordinate has valuation at most a-b, which is precisely what both obstruction tests use.

Proof: The endpoint law gives test 1, necessary and sufficient to connect the zero states. Any active coordinate with d_i>=b can be decreased to zero occupancy by repeated steps of size p^(a-d_i)<=q without raising the current loss. Here reaching P rather than 0 also counts as removing the coordinate's loss. Once all active coordinates have 1<=d_i<b, any nonzero change to one of them at width q must first bring its level to at least b. Indeed its new valuation equals that of the increment as the old valuation exceeds a-b. If test 2 passes, a move of size q on one affordable coordinate raises it to exactly b, and it can now be removed without further increase. Iteration reaches a zero state. If test 2 fails, choose occupancies with the obstructing levels; these exist since the levels are independent. No currently positive coordinate can be the first one of them to change. New partial coordinates coming from endpoints only spend additional budget, and simultaneous moves cannot offset the first jump because all originally positive coordinates that move would increase their charges. Thus that state cannot reach a zero state. This is an obstruction even when batches can touch multiple cycles.

## Closed form for equal lengths

If k>=1 and l_i=l, put M=floor(L/l). The exact whole-graph width is

    p^(a - min(a,ceil(M/k))).

To check: for any b>=1, if M<b the endpoint test already fails. Otherwise the worst shallow vector has each level <=b-1. If M>k(b-1), for deepest active coordinate d_max the promoted sum is at most (k-1)(b-1)+b = k(b-1)+1 <= M, and it can escape. If b<=M<=k(b-1), distribute exactly M among levels <=b-1. Budget is saturated, so any attempted first promotion fails. This gives the stated threshold, including M=0. Example: two squares, P=8, L=4. Their zero states can be joined at width 2, but the whole graph needs 4: the state with both occupancies 4 uses the full budget and is isolated at width 2.

Independent finite replay: built all states and tested literal width adjacency in 122 prime/capacity/length-count/cap/width cases, with k as large as four. Every test agreed. No claim is made about graphs whose cycle blocks overlap on an edge.
