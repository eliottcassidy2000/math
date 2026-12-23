# Fixed-weight sparse-flip box norm and the exact blind-set tariff
2026-12-23, Hadamard. A finite combinatorial and multilinear statement.

Let N coordinate positions represent a basis of F_{2^N}. Take k≥1 and the scalar function f(x_1,...,x_{k+1})=ell(x_1...x_{k+1}), ell a nonzero F_2-linear form. For each j≤k take two independent uniform m-subsets A_j,B_j of [N], and identify their difference d_j with the sum of their indicator vectors (symmetric difference). Let the x_i be uniform independent field elements.

**Exact box moment.** The signed k-th mixed Cauchy–Schwarz cube average is
D_{k,m}=1−(1−1/binom(N,m))^k.
Indeed distributivity makes the alternating cube sum the bit ell(d_1...d_k x_{k+1}). Once every d_j is nonzero, the product acts invertibly on the last uniform coordinate and the sign averages to zero; otherwise the sign is one. Distinct m-subsets give distinct basis vectors, so d_j=0 iff A_j=B_j, with exact probability 1/binom(N,m).

This is optimal among all probability distributions on fixed-weight masks: for any distribution w, two independent masks coincide with probability Σ_A w(A)^2≥1/binom(N,m), with equality exactly uniform. Consequently the moment cannot be smaller with arbitrary nonuniform sampling of m-subsets. For varying m_j it is 1−product_j(1−1/binom(N,m_j)).

**Exact blind-set debit.** For any blind set of s coordinates, uniform m-subsets land entirely inside it with probability b=binom(s,m)/binom(N,m). In the four-list case this replaces the with-replacement factor by b^4. Any application of four successive Cauchy–Schwarz steps to four omitted-coordinate checks then has a normalized discrepancy budget bounded by
b^{-4} * (1−(1−1/binom(N,m))^4)^{1/16}.
This is an exact finite expression; an upper estimate using the union bound is 4^{1/16} binom(N,m)^{63/16}/binom(s,m)^4. Thus the pure location-charge contribution is below one whenever
64 log binom(s,m) > 63 log binom(N,m)+log 4.
For a full trace bank the number of traces must still be charged separately. These formulas concern the finite cube/omitted-coordinate inequality, not an improved unconditional branching-program asymptotic exponent.

**Uniqueness of the constant blind-set bill.** Suppose m≤s≤N−m. If a law w on m-subsets has the same total mass inside every s-subset, it is necessarily uniform. Subtract the uniform law; the resulting signed weights a_T satisfy Σ_{T⊆S,|T|=m}a_T=0 for every s-set S. We prove a_T=0 by induction on m, starting with m=0. Fix distinct i,j and for every (s−1)-subset U of [N]\{i,j}, subtract equations for U∪{i}, U∪{j}. The induced weights a_{V∪{i}}−a_{V∪{j}} on (m−1)-subsets satisfy the same zero-sum condition, with parameters N−2,s−1,m−1. The inequalities still hold, so all these differences vanish by induction. Hence a_T is constant across every single exchange, and the graph of m-subsets under exchanges is connected. The zero-sum equations force this constant to vanish. This is a rigidity theorem for exact matching of all named omitted sets, rather than a symmetry heuristic.

For the six physical free chords of a five-label tournament, N=6,m=3 gives twenty equally likely masks and exact pair-collision probability 1/20. The k=4 cube moment is 1−(19/20)^4=29679/160000. This is a concrete count on the 64-address cube; it does not identify the twenty masks with the twenty historical metagraph reports without an additional verified map.

The above arguments apply to standalone finite-field arithmetic and combinatorial communication geometry; no operational cryptographic conclusion is inferred.
