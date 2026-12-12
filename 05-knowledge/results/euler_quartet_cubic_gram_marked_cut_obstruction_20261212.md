# A cut obstruction to realizing the cubic anchor Gram

The [integer cubic Gram barrier](kaczynski_anchor_spectral_cubic_integer_gram_barrier_20261212.md) has a trace obstruction to a hollow integral square root. A different obstruction uses the actual rows of a graph: it tolerates loops and proves a spectral-norm exclusion neighborhood of radius r/20 for Boolean regular roots. The mechanism couples two readings: a marked plus/minus overlap pays for the first-step cut, whereas the unmarked two-step sum requires that cut to be large.

Use the same parameters: r=q^4, n=r^2-r+1, g=q disjoint blocks each of size k=q^6, and S their union of size s=gk. Each block has two signs with equal size, encoded in b_j. Let Q be the proposed Gram, with Q1=r²1, Qb_j=lambda*b_j (lambda=k+r-3), and Q on the orthogonal complement of these g+1 vectors having eigenvalues r-1 and r-3. Off S, every cross entry from S is one. Within block j, an opposite-sign pair has codegree one if it is the designated matching pair and zero otherwise.

## A discrete marked-cut inequality

For any symmetric Boolean matrix A with row degree r (diagonal entries are allowed), put R=A². Let B be the total R-codegree between the two signs **within** blocks (each pair counted once), let L=sum_(x outside S,j)| (A b_j)(x) |, and denote by e_cut the number of edges between S and its complement. Then

    (1/(2r)) sum_(u in S,x outside S) R_ux <= e_cut <= 2B+L.

The left inequality counts each crossing two-walk by its crossing edge, with at most r extensions at either end. For the right one, at an outside row x let a,b be its numbers of plus and minus neighbors in block j. Since a,b are nonnegative integers, a+b <= 2ab+|a-b|. The product ab contributes to B as marked two-step overlaps with witness x; the difference is the leaked signed mode. Sum over outside rows and blocks.

In the exact model A²=Q, symmetry and commutation imply that A preserves the span of the b_j, so L=0. More explicitly every outside vertex that meets a block must then meet it in a single matched pair, and no such pair can have two outside witnesses. The right side of the cut inequality is at most s, but its left side is s(n-s)/(2r). This excludes even a looped symmetric Boolean root, without the zero-trace assumption.

## Quantitative separation

In fact suppose A is symmetric, Boolean, regular of degree r, and e=||A²-Q||_op<=r/20. Write P for orthogonal projection onto the b_j, and V for the projection onto the complement of P and the constant vector. Put E=A²-Q. From [A,A²]=0, the operator V A P satisfies

    (lambda*I-Q|_V) V A P = V[A,Q]P = -V[A,E]P.

The gap is k-2. Also ||V A||=||A V||<=sqrt(r+e) and ||A P||<=sqrt(lambda+e), by squaring these operator norms. Thus for sufficiently large q, ||V A P||<=3e/sqrt(k). Regularity removes the constant component of A b_j, and the P component is zero off S. Cauchy-Schwarz and summing over the g blocks now give L<=3g e sqrt(n)=o(sr).

Each block's opposite-sign sum changes from k/2 by at most e*k/2 (test the two sign indicators), so 2B<=s(1+e)<=sr/20+s. On the other hand the unmarked cut sum for R is at least s(n-s)-e*sqrt(s(n-s)); after division by 2r this is (1/2-o(1))sr. Contradiction.

Thus approximating this particular cubic Gram by a regular Boolean adjacency square costs Omega(r) in operator norm. The argument does not exclude cubic scaling for a different, realizable Gram; it shows that the counterexample remains separated even if one repairs its trace alone. The missing geometric condition is the integer cut inequality, together with leakage of the marked subspace.
