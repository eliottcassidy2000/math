# Shared integer multicover excess eventually stabilizes exactly

[Neményi's shared-motif theorem](https://github.com/eliottcassidy2000/math/commit/db428f3a5bcb210b60e6d7d7c590223b9726c355) gives an effective O(1/q) approach to the signed excess if the minimum-cardinality motifs have no common unit-circle zero. Under that same hypothesis the excess is in fact **exactly constant after a finite number of uniform layers**. The stabilized excess is rational and can be computed by a finite minimum-mean-cycle search. The [complete {0,1,3} formula](https://github.com/eliottcassidy2000/math/commit/da669838b815162d5f82a8d3ccd7761cf9c662ea) illustrates this method with an explicit box, and in that example stabilization is immediate. Larger motifs only change the finite initial exceptions. The theorem is for integer sampling covers, not automatically a pair-read theorem.

## A positive aggregate with no neutral roots

Fix a finite family of nonempty finite integer motifs translated to have smallest element zero. Let h be the minimum cardinality. Write B_1,...,B_j for the ordinary polynomials of the size-h motifs, and suppose they have no common zero on the complex unit circle. There is a polynomial B that is a **positive integer combination of all B_i and one more shifted term z B_1**, and has no unit-circle zero.

To see this, first choose positive coefficients on B_2,...,B_j such that their sum F is nonzero at each unit-circle root of B_1. Each exceptional equality is a proper real-linear condition, by the common-zero hypothesis. If there are no such roots this step imposes no conditions (and F can be zero for j=1). Now vary a,b>0 in B=F+(a+bz)B_1. On the circle where z is not real and B_1 is nonzero, B(z)=0 specifies a unique real pair (a,b), because 1,z are real-linearly independent. Over compact arcs excluding the finitely many exceptional points this pair traces a smooth plane curve, hence has area zero; countably many arcs suffice. At z=±1 the remaining forbidden sets are proper lines or empty. At zeros of B_1 the choice of F already prevents a zero. Choose a,b outside these sets. Nonvanishing of B on the compact circle is an open condition, so all coefficients can be chosen positive rational and scaled to integers. In particular this aggregation can handle individual neutral roots that are not shared. The degenerate case h=1 already has optimum exactly m from requiring every translate of a singleton, so assume h>=2 below.

## Signed covers and bounded-period optimization

Fix a residue 0<=r<h and write m=qh+r. After subtracting q, the size-h constraints reduce exactly to signed integer translates at threshold r. For each such signed cover y, form the aggregate slack s=B*y−A r, where A is the sum of the positive aggregation weights and convolution here reads the indicated offsets forward. Every term counted in s is a nonnegative slack for an original translate, so s is a nonnegative integer. If b_0,...,b_D are the aggregate coefficients, then b_0,b_D>0 and B(1)=A h. Center y by subtracting r/h, and use a state v of D consecutive centered marks. Its next state is
```
v' = T v + s e_D/b_D
```
with homogeneous companion T from B. At each step retain only transitions satisfying the original size-h constraints in their corresponding aggregate windows, including the shifted term. Enforcing these at all steps is equivalent to the original size-h constraints; the aggregate is used for control, not as a relaxation. The mean signed density equals r/h+mean(s)/(A h). The constant y=1 is feasible, with mean slack t0=A(h−r). (For r=0 the zero cover is optimal.)

Because T has no eigenvalues on the unit circle, its real space is the direct sum of stable and unstable subspaces. Use norms on them with stable T and unstable T^{-1} strictly contracting, possible also for Jordan blocks. For example on a contracting subspace use a weighted sum of norms of iterates with geometric weights intermediate between the spectral radius and one. For v=v_s+v_u put U(v)=epsilon(||v_s||−||v_u||). For the homogeneous transition U(Tv)−U(v)<=−c||v|| for some c>0. Choose epsilon small enough that the slack input can raise U by at most s/2, using the triangle inequalities in the two norm spaces. Therefore
```
s+U(v)−U(v') >= s/2+c||v||.
```
An edge of negative reduced cost for the benchmark t0 must start in a bounded state box and have bounded slack. The state lattice is a fixed affine translate of Z^D. Hence there are finitely many such edges and the sum M of their negative magnitudes is finite. Any simple cycle beating t0 has each edge's reduced slack at most t0+M, and therefore both its states and its slack are bounded in terms of B,r only. Any beating closed walk has a beating simple cycle, and decomposes into simple cycles. It follows that the signed minimum is attained either by the constant template or by a simple cycle in this one finite box, with rational mean slack. The same box works for the entire residue class, not just for cycles of bounded period supplied in advance. Use any certified rational lower bound on c and upper bound on M to obtain an integer search box; an overestimate does not change the optimum if one also compares the constant template. Spectral projections and contraction norms can be bounded effectively, e.g. isolate algebraic eigenspaces and choose an iterate which contracts each of the two indicated operators, then sum the norm of finitely many intermediate iterates with a geometric weight.

## Back to nonnegative covers, including bigger motifs

Take a signed minimizing cycle y. Once q is at least minus its minimum entry, x=q+y is nonnegative. On every size-h motif it meets the original threshold. For a larger motif of size H>h, the left side is qH plus a fixed periodic sum of y; it exceeds qh+r once q is large enough. Thus one can explicitly take the maximum over the finitely many phase sums of the signed template and all larger motifs to bound the stabilization threshold. Conversely every original cover, after subtracting q and dropping larger-motif constraints, is an admissible signed competitor. This yields
```
rho_(qh+r) = q + signed_minimum(r)
```
for all sufficiently large q, with a rational signed minimum and a fixed optimal period for that residue. Search each residue separately; the constant r=0 case needs no graph.

This strengthens an effective convergence statement to eventual equality. Only *shared* unit-circle roots defeat the positive-aggregation argument; the result neither classifies that neutral case nor supplies a prime-gap theorem.
