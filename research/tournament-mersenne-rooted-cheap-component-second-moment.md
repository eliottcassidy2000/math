# The rooted cheap-trade components have an exact second moment

In the [rooted cheap-trade graph](https://github.com/eliottcassidy2000/math/blob/baec57f6b0e64273579d4e415bf06741d792d508/research/tournament-mersenne-cheapest-rooted-trade-components.md), let L=m−1 and let s_C be the size of a component. The cheap unordered pairs of labels are precisely the edges of P_L. Write f(1)=1, f(2)=2 and f(b)=4 for b≥3. The exact second moment is
     
    Σ_C s_C² = Σ over ordered compositions (b_1,…,b_j) of L
                         j! · ∏ f(b_i).
     
The sum counts ordered pairs of packings in the same component, including identical pairs.

## Proof by marked differing pairs

Two orders lie in one component iff all their differing comparisons belong to the path P_L. Their differing comparisons form connected blocks along the path, not necessarily matchings. Each nontrivial block of b labels must be contiguous in both orders: a label outside it has fixed comparisons with all its members and cannot lie between endpoints of a differing comparison. Connectivity gives uniform side relative to the whole block. In a block all consecutive path comparisons must reverse, and longer comparisons must stay. Regard the two orders as linear extensions of their common expensive comparisons. By the rooted component theorem, within a connected incomparability path of b vertices the component consists of matchings of adjacent swaps applied to the path order (or its reverse). For their difference to be exactly the whole path, the two matchings must partition its b−1 edges. There are exactly two alternating choices, and two path orientations when b≥3; for b=2 the orientations describe the same two possible orders. Thus a differing block of size b has local factor 2 for b=2, and 4 for b≥3, while a singleton has factor one.

Consequently the complete second moment is
     
    Σ_C s_C² = Σ over ordered compositions (b_1,…,b_j) of L
                         j! · ∏ f(b_i),
     
where f(1)=1, f(2)=2, and f(b)=4 for b≥3. The composition is taken along the **cheap label path**, not along the order of the walk; the j! chooses the arbitrary common placement order of the blocks. For a block of length b≥3, its internal expensive comparisons cannot have any reachability relation between its adjacent labels, since the two orders reverse all such pairs. Thus the classification of a connected incomparability block applies with no need to count the same pair twice. The composition identity also separates any desired swap distance: a block of size b contributes b−1 differing pairs, so insert z^(b−1) into f(b) to obtain the full histogram of cheap distances.

Direct enumeration of orders for L=1 through 8 gives the second moments 1, 4, 18, 88, 508, 3372, 25388, 214492, respectively.
