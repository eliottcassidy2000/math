# Principal partitions solve the pooled Gaussian certificate exactly

[The weight-ordered local-rate certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/3e6f30f0d33ffea79b07c15687f9dbeb0dc49476/research/parity-gaussian-weight-ordered-local-rate-certificate.md) proposes minimizing a separable Hölder cost over information-basis marginals. This minimization has an exact principal-partition formula, with a simple rigidity test for when the resulting Hölder envelope itself is exact.

Let z_i=|tanh(tw_i)|. First shorten the dependency code at all zero sites (terms using a zero site vanish) and discard zero columns if desired. Assume 0<z_i<1 below, put a_i=−log z_i, and let M be the named generator-column matroid. Over its basis polytope minimize

    Σ_i f_i(p_i),     f_i(p)=p log(1+e^(−a_i/p)), f_i(0)=0.

## Only the slope order matters

There is a common strictly convex increasing perspective shape g(q)=q log(1+e^(−1/q)), g(0)=0, with f_i(p)=a_i g(p/a_i). The derivative ordering at any p is therefore exactly the ordering of p_i/a_i. The same ordering is obtained from the weighted quadratic Σ_i p_i²/(2a_i). A minimum of a differentiable convex function over the basis polytope minimizes the linear functional given by its gradient there; the converse follows from its tangent bound. Matroid greedy shows the minimizing face of a linear functional depends only on the weak order of its weights. Consequently the two objectives have the **same unique minimizer**. This is a specialization of the [weighted principal partition framework](https://www.kurims.kyoto-u.ac.jp/~fujishig/Preprint010208.pdf); the argument and formula below are self-contained for the basis cost here.

Find the largest minimizing set A of rank_M(S)/a(S) over nonempty S, with a(S)=Σ_(i∈S) a_i. Its ratio is lambda; on A set p_i=lambda a_i. Contract A and repeat. The largest minimizer exists: rank minus lambda a is nonnegative and submodular, so its zero sets are closed under union. Each later ratio is larger unless the process has ended, since a set of lower or equal ratio after contraction would yield a better or strictly larger minimizer before contraction. The assigned p is feasible: within the first block p(T)≤rank_M(T), and for arbitrary T use

    rank_M(T∩A) + rank_(M/A)(T∖A) ≤ rank_M(T)

by submodularity, then induct. The cumulative blocks have tight rank sums. Their ratios are ordered, so the assigned p is on the greedy minimum face of its gradient. This proves the construction.

If the resulting blocks have total costs a_j and rank increments r_j, the exact minimum Hölder certificate is

    Σ_(j:r_j>0) r_j log(1+exp(−a_j/r_j)).

There is no numerical convex search over basis distributions needed for this expression. The remaining optimization is the weighted principal partition of the named rank function.

## When Hölder loses nothing

For interior z, the optimum equals the **exact** log of the positive codeword sum iff all distinct nonzero column types are independent. Equivalently the code decomposes into disjoint repetition blocks in its actual row coordinates. This condition concerns exactness of the Hölder cost, not whether the true Gaussian inequality can hold.

For necessity, an omitted nonzero type (a coordinate with p_i=0) causes strict loss when its factor is dropped: a word uses it and every product is positive. Otherwise equality of the weighted Hölder comparison requires all bases used by the marginal distribution to give proportional functions on codewords. They are all one at the zero word, so the functions must coincide. Taking logs gives equality of their weighted sums of the type indicators 1_(a·v=1) as functions of the codeword label a. Distinct nonzero types give linearly independent indicator functions over R: each is (1−chi_v)/2 and the nontrivial characters are independent. A basis never repeats a type, and all weights a_i/p_i are positive. Hence every basis in the distribution uses the same set of types, which must contain all types once no nonzero column is omitted. For sufficiency, independent types give a direct product of one-bit choices, so the true codeword sum factors as ∏_v [1+∏_(i of type v) z_i]. The principal partition gives exactly its logarithm: each parallel class has rank one, and classes tied in density may be combined without changing that value.

## Four sites where pooling strictly helps

For a single parity constraint on four sites, take z=(1/10,1/10,1/2,1/2). The exact pooled cost is log(1+1/400)≤1/400. The Gaussian slack from just the two z=1/2 sites is at least 1/96, using D(z)≥z^4/12. Yet the coordinatewise capacity test rejects: for every 0<z≤1/2,

    D(z) ≤ z^4/[6(1−z²)] ≤ (2/9)z^4,
    f_z(1/4) ≥ (1/4)(z^4−z^8/2) ≥ (31/128)z^4.

The first bound follows from H_j≤(j−1)/3 in the positive coefficients H_j/(2j) of D; the others are elementary. Hence every individual capacity is below 1/4 and their sum cannot cover even the rank-one cut. Pooling genuinely certifies a case that the coordinatewise capacities cannot. This is an exact fixed-weight example, not a universal four-row Gaussian claim or a deterministic Chowla estimate.

## Archive parallels

- [Color-driven Fibonacci ropes](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/05-knowledge/results/color_ferrers_ropes_tournament_seams_20261203/README.md) separate physical color blocks from their aggregate lengths; the principal partition similarly keeps named blocks even when two happen to have equal ratios.
- [The marked modular-clock dictionary](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/05-knowledge/results/marked_modular_clock_recursive_dictionary_20261208.md) distinguishes Boolean, signed, and exact route counts. Here a positive codeword sum equals its surrogate only in the independent-type case.
- [One eighth-wedge frieze diamond](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/research/frieze_wedge_factoring_and_quadratic_polynomial_hierarchy.md) separates the arithmetic operation from its certificate cost. The four-site example likewise prices two distinct verification regimes on the same data.
