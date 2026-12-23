# Minimal-seam pair cancellation compiler, exact weighted contradiction width

This refines the four-incidence paired-row compiler to a connected underlying graph H on n≥2 vertices, any finite abelian charge group A, and arbitrary positive integer variable read costs. Every variable column sums to zero. Use two rows i+,i− per vertex. For each oriented edge i→j of H make a column with entries +1,−1 on i+,i− and −1,+1 on j+,j−. This retains the line graph of H in the primal graph. Order vertex pairs 1,…,n in any order. Add only n private seam columns: one joining i− to (i+1)+ for i=1,…,n−1 (ordinary oppositely signed incidence), and one internal pin joining 1+ to 1−.

## Unique global dependency and optimal number of seams

For any field, a left-kernel vector x has z_i=x_{i+}−x_{i−}. The original edge columns impose z_i=z_j along H. Connectedness makes all z_i equal. The pin forces z_1=0; the n−1 path seams then force every x_{i+}=x_{i−} to the same global constant. Thus the matrix has rank 2n−1 over Q and every prime field. In particular all nonzero integral Smith factors equal 1, and the image is exactly the integer zero-sum row lattice. The same statement holds over every finite abelian group by integral Smith reduction. Every charge vector of nonzero total is inconsistent, but omitting ANY single equation is satisfiable (choose the omitted charge to bring the total to zero).

The original edge columns alone have rank n−1, because they are the ordinary oriented incidence matrix of H injected into the pair-difference row subspace. To reach rank 2n−1 requires at least n additional columns of any kind; the n private seams above attain this exactly. Unlike a full private path on 2n rows, which pays 2n−1 seam columns, this construction reuses the native connected edge equations to enforce the remaining n−1 dependencies.

## Exact contradiction width

Let B=max weighted row support size. Below B, one row cannot be read in full; satisfying all other equations globally supplies consistent positive local marginals for all accessible scopes, also signed marginals.

At B, process consecutive pairs in the marked order 1+,1−,2+,2−,…,n+,n−. The Fourier character of a prefix has nontrivial entries on the following columns only. Before each pair the unique entering seam is live (none for pair1). After its first row the entering seam is canceled and every incident native edge becomes live, together with the internal pin only in pair1. After its second row every incident native edge and the pin (if present) cancels, leaving only the outgoing seam. Thus at every row the union of the before/after live supports is exactly contained in that row's support. For a character detecting the nonzero total charge, transport around the full prefix yields a contradiction. This works with arbitrary positive weights and finite abelian A; it requires no nonmonotone paths, nor does it assume that phases reflect an ordinary graph cut. Both positive and signed first-impossible budgets therefore equal B exactly.

With unit costs, write d_i=deg_H(i). For this endpoint-pin schedule,
B=max(d_1+2, max_{i>1}(d_i+1)).
If H is irregular, choose a nonmaximum-degree vertex as the first pair; the resulting exact width is Δ(H)+1. Hence arbitrarily large odd square grids (Δ=4) have exact contradiction width FIVE rather than six, while the primal treewidth diverges. On regular H this construction costs Δ+2; no claim that another compiler cannot improve it.

For groups of odd order and connected nonbipartite H, an alternative saves even the pin: use a signless native difference column (+1,−1) on BOTH endpoint pairs. Then the z equations force z_i=−z_j; the odd cycle forces 2z=0, hence z=0. This works on every odd-primary group, and n−1 path seams suffice; B=Δ+1 at unit costs without irregularity. The n−1 lower bound is rank-based over an odd prime. It does NOT work at characteristic two, where the pin is indispensable for the stated orientation.

Verification: 900 random connected graphs on 2–10 vertices, exact modular rank at 2,3,5,7 (3,600 rank tests), and exact integer prefix-support unions compared against maximum row size (900 tests). Zero discrepancies. The argument itself is uniform in n, weights, and group.

Archive connections: the mixed direction missed by two lattice reductions is an actual rank defect, not a covariance artifact; the one-bit-lift rooted integral Smith calculation uses exactly such unimodular pair-difference coordinates. The {2,4,8} rail distinguishes odd-characteristic cancellation from the single surviving characteristic-two pin. The older p²qr divisor-board decomposition F=U+S likewise supplies independent primitive directions that need not be purchased again by auxiliary rows. This is a finite local-gluing theorem, not an unconditional absolute shtuka or Collatz result.
