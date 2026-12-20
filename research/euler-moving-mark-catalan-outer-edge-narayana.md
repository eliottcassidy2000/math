# The Catalan optimum has an exact outer-edge split

The [classification of all maximum-distance moving-mark banks](https://github.com/eliottcassidy2000/math/blob/5d58669a486178f88707fea69c932c96198a13e7/research/gilbreath-moving-mark-all-optimal-maximum-distance-banks.md) gives Catalan numbers C_t C_(n−t) when the unique transition is at t. The exact extra-edge count at **one named outer boundary** has a Narayana refinement. This keeps direction in the Catalan decomposition.

For a side with m internal nontransition vertices, mark an edge incident to boundary 0 by x. Each side is a two-colored Motzkin path: an up step has weight 1, a down step x (both edges chosen), and the horizontal types have weights 1 and x (which outer boundary supplies the one edge). Write H(u,x) for its generating series by length and boundary-0 count. First return gives

    H = 1 + u(1+x)H + u²xH².

Set Y=uxH. Then Y=u(1+Y)(x+Y). Lagrange inversion gives, for 0≤r≤m,

    [u^m x^r] H = binom(m+1,r) binom(m+1,r+1)/(m+1).

Thus the count at each total number of extra edges from boundary 0 is the convolution of the Narayana rows of sizes t and n−t, shifted to start at r=0. The two side paths are independent choices. For instance n=6 with transition t=3 gives 25 banks and split counts (1,6,11,6,1) across zero through four extra edges incident to boundary 0.

The same automaton prices arbitrary interval costs *among cardinality-optimal banks*. At a nontransition vertex, choosing zero edges is an up step of cost 0; choosing one edge is one horizontal step of the corresponding cost; choosing two is a down step of their summed cost. Keep the minimum cost at each nonnegative height, insist on height zero at the end, and add the compulsory transition-star cost. There are O(n²) states. This does not claim minimum cost among larger banks. This refines the synthetic moving-mark selector only; no assumption about a later prime prefix is used.
