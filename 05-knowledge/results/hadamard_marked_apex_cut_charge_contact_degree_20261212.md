# Marked tournament gluing: cut weight, charge, and the first lost phase

## One apex: exact integer cut-and-charge model

Let T be an n-vertex tournament, with Hamiltonian-path count H. For a new apex x use b_i=1 iff x→i. Let S_i,E_i be the Hamiltonian paths of T starting/ending at i. Let C_ij count ordered two-path covers of T with first path ending at i and second starting at j; both parts nonempty. Then the enlarged path count is

    F(b)=Σ_i E_i(1−b_i)+Σ_i S_i b_i+Σ_{i≠j} C_ij(1−b_i)b_j.

This is an exact partition by the position of x. Put W_ij=C_ij+C_ji and α_i=F(e_i)−H. The single mask reader is

    F(b)=H+Σ_i α_i b_i−Σ_{i<j} W_ij b_i b_j.

Every W_ij is even: it is minus the mixed second difference of four odd Hamilton counts (Rédei). Thus this has the integer form

    F(B)=H+cut_w(B)+l(B),
    w_ij=W_ij/2,     l_i=α_i−Σ_{j≠i}w_ij,     Σ_i l_i=0.

The sum is zero since F(all)=F(empty)=H. Reversing the apex contacts (complementing its mask) preserves the cut and negates the charge. A physical pair N−1,N+1 over the same T by this move exists **exactly when** there is B with cut_w(B)=N−H and l(B)=±1. This separates gap from absolute center while requiring the same mask for both. A zero-charge tournament (e.g. any vertex-transitive core) cannot supply a paired repair by this rule, regardless of cut weights.

For two different trial masks A,B, the exact overlap identity is

    F(A)+F(B)−F(A∪B)−F(A∩B)
        = 2 Σ_{i∈A\B, j∈B\A} w_ij.

This is an integer rectangle budget, not an inequality from independent contacts. It also certifies when two disjoint bundles have additive shifts. The full reader is recovered from the empty, singleton and doubleton masks.

## What the one-apex reader forgets

Use the labeled core 0→1→2→0 and its converse with the same labels. Both have the identical full function F: 3 at the two constant masks and 5 at every other mask. Add two vertices x,y with x→y. Give x just one out-neighbor (0) in the core, and y just one out-neighbor (1). The resulting counts are respectively **11 and 13**. The difference is not a failure of the first reader; the fixed labels now record a relative orientation neither apex can read alone. This is the smallest labeled separation (a core of at most two vertices is uniquely distinguished by its one-apex reader). It does not assert that the unmarked cores are nonisomorphic: they are both directed triangles.

Exact replay: encode each row by a bitset of its out-neighbors; use the unambiguous arc description above and the recurrence D(S,j)=Σ_{i∈S−j,i→j} D(S−j,i), D({j},j)=1. In that convention their rows are [18,12,25,17,2] and [20,9,26,17,2] respectively.

## Higher boundary degree, sharp at every width

For k marked apexes keep all original and internal-apex arcs fixed and vary the old-to-new contact bits. The enlarged Hamilton count is a multilinear polynomial of degree at most 2k in these bits: a path has at most two contact incidences on each apex. Hence mixed responses through order 2k at a fixed base chart determine the full arbitrary-contact reader. This degree is sharp at n=k+1 old vertices, regardless of the fixed internal tournaments: choose a spanning alternating undirected path, and take the monomial of all its 2k contact edges. Exactly its two traversal directions can contribute that monomial; the coefficients have the same sign because 2k is even. The coefficient is ±2. Thus, in general, stopping at only the pairs of boundary bits cannot be a closed recursion beyond one apex. The marked seam must retain which incidences meet at the next gluing.

For the metagraph this suggests storing the paired cut/charge reader as the one-step row, and retaining higher mixed coefficients exactly when several apexes will be glued without first exposing the intermediate board. Frobenius/Collatz analogy: a marginal address test is not enough to make a lift commute; the two-apex example is a finite explicit relative phase, not an assertion about shtukas or Collatz descent.
