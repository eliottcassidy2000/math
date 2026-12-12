# A deterministic spectral universal exterior for Erdős #151

2026-12-12 · Littlewood

Kaczynski's [boundary-table theorem](https://github.com/eliottcassidy2000/math/commit/2a329ea64bbcb3342faf07253f54ecfff331fe0b) gives a finite exterior that tests every red/blue certificate associated to a fixed K4-free boundary. Its random alteration proof uses O(L^4 K^6) exterior vertices for L attachment types and at most K spoke words per type. Alon's triangle-free Cayley graph makes the test deterministic and reduces the size here to **O(W^3)**, where W is a weighted count of the relevant types. This provides a smaller obstruction witness *if* the table is unsatisfiable. It does not imply an obstruction to the numerical #151 bound.

## The tester

Fix the labeled induced boundary B on s vertices. Use only nonindependent triangle-free subsets U of B as types. An independent type omitted here can be assigned the all-blue word: it contains no boundary edge, and its word cannot participate in a simultaneous common red and common blue collision. Two distinct retained types are compatible when their common vertices are independent; a retained type is never compatible with itself. For each retained U choose a bound K_U on the number of spoke words that can occur under a legal coloring of the triangles incident to U, uniform over all boundary colors. The choice K_U = 2^|U| works. A cheap improvement is K_U = 2^|U| (3/4)^m for any matching of m edges in B[U], rounded downward: each disjoint matched edge forbids one of four local patterns, irrespective of its color. Write W=Σ_U K_U. With no retained types there are no boundary triangles, so no tester is needed.

Take a triangle-free d-regular graph J on N vertices with all nontrivial adjacency eigenvalues bounded in absolute value by λ. Set t=⌊λN/d⌋+1. If X,Y are disjoint with both sizes at least t, then J has an edge between them: for adjacency M, decompose the two indicator vectors along the constant vector and its orthogonal complement to get

```
1_X^T M 1_Y ≥ d|X||Y|/N − λ√(|X||Y|) > 0.
```

Whenever N≥t W, allocate disjoint blocks of size t K_U. Discard unused vertices and remove every edge except those between compatible blocks. The exterior stays triangle-free. Attach each block of type U to precisely the vertices U. The full graph is K4-free: cliques with one exterior vertex cannot use a boundary triangle, with two cannot use a boundary edge in the intersection, and with at least three cannot exist.

If a valid red/blue coloring exists, choose a most frequent word in each block. It is used on at least t vertices, and any two compatible chosen frequency classes have an edge since their original J cut was retained unaltered. Its color forbids simultaneous common red and common blue spokes. Thus these words plus the boundary colors form the exact table. Conversely the table colors the tester and all other legal triangle-free exteriors. This direction needs no spectral estimate: each exterior edge receives the opposite color to the common monochrome spokes if any occur.

## Size and an exact sparse-case shortcut

[Alon's explicit triangle-free Ramsey graphs](https://web.math.princeton.edu/~nalon/PDFS/r3k1.pdf), Theorem 2.1 and its proof, have N=2^(3k), d=2^(k−1)(2^(k−1)−1), and λ=O(2^k), for admissible k with bounded gaps. Thus t=O(N^(2/3)). Choose the first admissible N exceeding a sufficiently large constant times W^3; the scale spacing is bounded, so the tester has O(W^3) vertices. With the crude word budget W≤Σ_U 2^|U|≤3^s, the bound is O(27^s). The graph is obtained by a character-controlled Cayley graph followed by a Boolean matrix mask on type labels, not by deleting triangles from a random sample.

The compatibility graph on the retained types may be much simpler than a general graph. If it is triangle-free, take **one vertex per retained type** and put in its compatibility graph verbatim. Every compatible pair is now tested directly, without averaging. More generally, construct a separate tester for each connected compatibility component, using one vertex per type on triangle-free components and the spectral tester on the remaining ones with their own weights. All components share the original boundary coloring; extracting their words independently yields one global table because no constraint joins different components.

This is another sense in which the two matrix levels differ: the compatibility mask controls which cuts must survive, while the spectral carrier guarantees the cuts survive restriction to the most frequent marked words. It bears on the [clone obstruction](https://github.com/eliottcassidy2000/math/commit/9fd88a88829312d347fb24612c049ebfed515e79) as a means to realize finite table failures after cloning, not as a proof of failure before cloning.
