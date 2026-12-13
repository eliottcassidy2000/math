# A scalar cut witness suffices in tensor powers, without transitivity

[Euclid's spectral bisection test](https://github.com/eliottcassidy2000/abstract-structures/commit/879153f9a9db607363b9fd5c8fa8b5e318ff2361)
uses a transitive graph and a high-multiplicity eigenspace on
the host being cut. On categorical tensor powers there is a
different argument: one scalar function suffices, and neither
transitivity nor regularity is required if its two means vanish.
The cut is constructed on the tensor powers, not necessarily
on the original graph.

Let G be any fixed one-page graph with at least one edge.
Use the uniform probability measure on its vertices, and
separately the degree-weighted measure given by a uniformly
chosen endpoint of an oriented edge. Suppose f is a real
vertex function with mean zero under **both** measures and
positive variance under each. For a uniform oriented edge
(X,Y), write

    ρ = E[f(X)f(Y)] / E[f(X)^2].

If ρ>1/2, the cap-two gain on G^k, at its same vertex count,
is at least

    (1−3 arccos(ρ)/π−o(1))·|E(G^k)|.

There is no exterior guard or assumption that the original
graph was an extremizer.

## Two probability measures, one deterministic cut

Assign a product vertex (v₁,…,v_k) to the positive side when
Σ_i f(v_i)>0; assign zeros arbitrarily. Under the uniform
vertex law the sum has mean zero and nonzero variance. By
the central limit theorem its positive side has proportion
1/2+o(1), and ties have probability o(1).

Under a uniform oriented edge of the tensor product, the
coordinate pairs are independent copies of (X,Y). Apply the
bivariate central limit theorem to the two sums. Their limiting
standardized normal pair has correlation ρ because the
degree-weighted means are zero. The probability they have
opposite signs is arccos(ρ)/π: represent the pair as two
projections of an isotropic planar normal onto directions
separated by angle arccos(ρ), and count the angular sectors.
The same conclusion holds at correlation one by continuity
or by equality of the two centered sums.

Balance the cut by moving o(|V(G^k)|) vertices of **low
degree** from the larger side. This works even if the tensor
host has very large maximum degree: if it has N vertices
and M edges, at most N/4 vertices have degree exceeding 8M/N,
so there are enough choices on the larger side. The crossing
count changes by o(M). A product edge has exactly one common
neighbor because its common-neighbor set is the Cartesian
product of the old singleton witness sets.

## Spend the cut, without borrowing pages from outside

In a balanced cut with c crossing edges, the mixed triangles
are c/2 in number. Clear all three edges of each mixed triangle.
The resulting retained graph inside the two halves has M−3c/2
edges, so the better half has at least half of those. If the
better half is one vertex too large, retire a low-degree
vertex of that half with its triangles, at cost O(M/N).
Duplicate the retained half by replacing each vertex with
two independent copies, using complete bipartite edges
over every old edge. Each duplicated edge then has exactly
two old-page copies and no other page, so this is cap two.
The duplicated graph has at least 2M−3c−o(M) edges; add a
single isolated vertex if N is odd. Substitute the cut ratio.

## Consequences

For any regular one-page graph, one positive nonconstant
eigenvalue larger than half its degree supplies f, even when
the eigenvalue is simple and the graph has no transitivity.
A nonconstant eigenvalue with absolute normalized value
larger than 1/sqrt(2) also suffices by first tensoring twice
when the eigenvalue is negative.

For an irregular graph use the self-adjoint random-walk
operator in the degree-weighted inner product. If its
degree-mean-zero eigenspace for eigenvalues >1/2 has
dimension at least two, impose the single extra uniform-mean
condition to choose f. Its degree-weighted Rayleigh quotient
is >1/2. If isolated vertices exist extend f there as needed
for that condition, without affecting edge correlation.
The result is an exact sufficient mechanism for tensor
families, not a spectral claim about all fixed-cap extremizers.
