# Most metagraph lines move less than the vertex-height fluctuations

Take a uniformly random Hamilton-path tiling on n labels, i.e. force the spine 1→2→…→n and choose the chords independently and fairly. The other endpoint of its metagraph line reverses **all chords** while preserving the spine. The statements below count lines with their tiling multiplicity, not uniformly among distinct adjacent class pairs. Set μ=n! / 2^(n−1), the expected path count in a uniformly random labeled tournament (see [Alon](https://web.math.princeton.edu/~nalon/PDFS/hamilton.pdf)). Let Y=H/μ.

**Result.** For paired tilings T,T' one has E|Y(T)−Y(T')|=O(n^−1). For an ordinary random tournament the vertex-height standard deviation is asymptotic to √(2/n). So the paired line moves on a strictly smaller relative scale than the unconstrained height fluctuations.

## Exact Fourier weights

Use independent ±1 arc signs and expand each directed-path indicator. The coefficient of an unordered edge set S vanishes unless S is a disjoint union of undirected paths and every nontrivial path component has even edge length. Indeed a set of edges of one permutation is a linear forest; reversing one of its contracted path blocks changes its sign if that block has odd length. For a linear forest of k edges and c nontrivial even components, all signs agree after choosing a direction per block, and the normalized coefficient has absolute value 2^c/(n)_k: contract the blocks and count (n−k)! orders and 2^c orientations.

There are (n)_(k+c) · binom(k/2−1,c−1)/(2^c c!) such support sets. This yields the exact relative variance as the sum, over even k≥2 and 1≤c≤k/2 with k+c≤n, of

    2^c/c! · binom(k/2−1,c−1) · (n)_(k+c)/(n)_k².

Here (n)_r is falling factorial. The leading k=2,c=1 term is 2(n−2)/[n(n−1)]. The higher-degree squared norm is O(n^−2). For example bound the falling-factorial ratio by 1/(n−c)_(k−c)≤(e/(n−c))^(k−c), use c≤n/3, k−c≥k/2 and the geometric tail starting at k=4. The falling-factorial inequality follows because the geometric mean of the largest r factors of N! is at least that of all factors, and N!≥(N/e)^N.

## Why the quadratic signal cancels on the line

Let s_j=outdegree(j)−indegree(j). The degree-two term of Y is

    Q(T) = [n(n−1)−Σ_j s_j²]/[n(n−1)].

At each center j, two incident signs contribute with opposite orientations through j; summing them gives [(n−1)−s_j²]/2, with Fourier magnitude 2/(n)_2. Now write each score as s_j=p_j+c_j with the forced-spine part p=(1,0,…,0,−1) and the chord part c. Chord reversal changes c→−c. Therefore the **entire** quadratic difference is

    Q(T)−Q(T') = −4(c_1−c_n)/[n(n−1)].

The interior contributes nothing. Each endpoint chord score has standard deviation O(√n), even with the shared chord, so its contribution to mean absolute line gap is O(n^−3/2).

## Transporting the higher terms to the correct sampling law

For any relabel-invariant function f, the forced-path tiling distribution satisfies E_tiling f = E_uniform[Y f]. To see this, by relabeling all n! possible directed Hamiltonian paths give the same conditional expectation, and summing their indicator functions gives H. For the invariant remainder R=Y−1−Q, Cauchy–Schwarz now gives

    E_tiling |R| ≤ (E_uniform Y² · E_uniform R²)^1/2 = O(1/n).

The complemented endpoint has the same marginal so its remainder costs the same. Combining with the exact endpoint term gives the claimed gap bound. Nothing in this argument asserts that the set of attainable heights is an interval; it separates a rigorous line statistic from the pointwise selector.
