# Rainbow trade connectivity needs the most expensive swap

The [exact adjacent-swap formula](./tournament-mersenne-adjacent-swap-exact-repair-distance.md) says swapping consecutive steps whose even cyclic exponent gap is e replaces 2^e−1 progression triangles. Modulo translation, the graph of maximum rainbow packings first becomes connected at budget **2^(m−1)−1 per swap**. Just below that budget it has exactly **m−1 components**. At 31 sites the cheap three-for-three trades leave four separate components; the 15-for-15 trades first link them. This is about paths of adjacent-order swaps, not the cheapest arbitrary trade with the same endpoints.

## The forbidden-pair graph encodes the components

Fix a replacement cap B. On the m step labels form the graph D of pairs whose swap would cost more than B. Turn a cyclic order of step labels into any linear rotation, and orient the edges of D from earlier to later. This orientation is acyclic.

Two basic operations describe exactly the allowed motion. Swapping adjacent labels not joined in D preserves the acyclic orientation. All linear orders giving the same orientation are connected by such swaps: to change one linear extension to another, bring the desired first label to the front across only incomparable predecessors, and induct. Incomparability in the transitive closure implies no D edge. On the other hand changing the rotation by moving the first vertex to the end flips a source to a sink (and rotation backward is the inverse). Every source may be put first using the same linear-extension swaps. Therefore the components of the allowed cyclic-order trade graph are in exact correspondence with the equivalence classes of acyclic orientations of D under source-to-sink flips and their inverses. This statement works at every cap, regardless of whether D is connected.

## The last cap is sharp

Below the largest allowed cost, the cyclic neighbor pairs of the *exponents* are forbidden: their even gap is m−1. Just below that cost, all other pairs are allowed, so D is the m-cycle 0–1–…–(m−1)–0. An acyclic orientation of this cycle has k forward edges relative to the fixed circuit, with 1≤k≤m−1. A source or sink flip exchanges one forward and one backward direction, preserving k. Conversely every neighboring exchange of unequal directions in the circular word is just such a flip, and these exchanges connect all words of fixed weight. Thus there are exactly m−1 components at this cap. Smaller caps cannot be connected because every move available there is also available here. At the largest cost every adjacent swap is allowed and arbitrary cyclic orders communicate.

The invariant is a finite circulation on the forbidden exponent cycle. It is distinct from the physical leave cycle on Z/(2^m−1): the former obstructs paths of cheap repairs between different physical leaves; the latter describes the uncovered pairs of each single packing.
