# The exact cut law for arbitrary anti-paired four-site blocks

Partition a tournament into four-site blocks, with sites (a,b) indexed by two bits. Suppose the common anti-involution flips b everywhere. In each block let the chosen exchange flip a, and independently choose which blocks to exchange. Write x_i for the 0/1 exchange bit of block i. The total number of orientation disagreements under any such product has the exact form

    D(x) = sum_i h_i x_i + sum_{i<j} w_ij |x_i-x_j|,

where all coefficients are nonnegative integers. This extends the complete-graph Laplacian for the peer's special checkerboard. It counts total arcs, not maximum disagreement degree.

## Local law and all possible slab weights

Fix a cross slab i<j. Write its orientation sign from (a,b) to (c,d) as (-1)^d g_{b XOR d}(a,c). This parametrizes every allowed slab: the two functions g_0,g_1 are arbitrary ±1 tables on a two-bit square. On one of these tables write g=U+V(-1)^a+W(-1)^c+Z(-1)^(a+c) with normalized Walsh coefficients. Translating by (x_i,x_j) gives disagreement fraction [1−E g(a,c)g(a+x_i,c+x_j)]/2. Orthogonality, and the eight physical arcs for this table, yield exact cost

    8 V² x_i + 8 W² x_j + 8 Z² |x_i-x_j|.

Every square table is either a signed character (one of eight tables) or has one exceptional sign (the other eight). In the latter case every Walsh coefficient has absolute value 1/2. Thus one table contributes the coefficient triple (left field, right field, cut weight) from
    (0,0,0), (8,0,0), (0,8,0), (0,0,8), (2,2,2).
In a planted tournament these five possibilities have probabilities 1/8, 1/8, 1/8, 1/8, 1/2 independently for the two tables of each slab and across slabs. Add the two field contributions to their respective vertices and the internal-block disagreement to h_i. The witnesses for submodularity are thus literal squared amplitudes, not an assumption of ferromagnetic signs.

Consequences: any simple graph can be the exact cut graph (use two product characters for an edge, two constant characters for a nonedge). The original checkerboard is the complete graph with every w_ij=16 and h_i=2. For general slabs the least total damage from a nonempty set is found by pinning each candidate i in turn to the source in a min-cut network and taking the best value: connect block i to the sink with capacity h_i and each pair by undirected capacity w_ij. No claim about arbitrary permutations or planted extreme tails.

## Hostile example: equal energy, different worst row

Use two blocks whose internal exchange changes precisely the two transposition arcs, one per site. Take both cross tables with a single minus sign, first at (a,c)=(0,0). In board A the second minus sign is also at (0,0); in board B it is at (0,1). The two boards have identical total energy for every exchange subset since both local coefficient triples are (2,2,2) in both boards. Exchange only the left block. Its cross disagreement degree is two at every site in both boards, so its total is three at every site. On the right, A has degree four at the two c=0 sites and zero at c=1; B has degree two at every site. Thus the maxima are 4 and 3. To read row maxima one must keep the minority position, not merely its Walsh power.

Source distinction: [whole-pair Poisson law](https://github.com/eliottcassidy2000/math/commit/c5507a6875df66c52ff22a9865f28b25c62ffed3) concerns a single-transposition extreme and does not imply this deterministic multi-exchange cut identity.
