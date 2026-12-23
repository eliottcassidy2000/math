# Exact depth-width tradeoff of marked complete-graph parity contradictions

23 December 2026, pure mathematical pass 169. [Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000169-frege-superquadratic-lower-bound/README.md) motivates distinguishing nonlocal XOR conservation from local proof lines. We deliberately use a different, elementary restricted proof model, not its Frege system or lower bound.

On each edge of K_n, n>=2, put a named binary variable x_e. At vertex v impose sum_{e incident v}x_e=b_v over F_2, where sum_v b_v=1. The system is inconsistent. A proof line is either one original equation (depth 0), or the XOR of two previous lines (depth 1+max of theirs), with unlimited reuse. The width of a line is the number of physical edge variables with nonzero coefficient. The proof ends with 0=1. This also applies to the underlying complete graph of any labeled tournament; the edge directions do not change binary incidence.

**Theorem.** At proof depth D>=ceil(log_2 n), the minimum possible peak width is exactly

    s_D(n-s_D),   s_D=max(ceil(n/3), n-2^(D-1)).

Every optimum value can be attained by a proof tree which uses each of the n original equations exactly once. Below ceil(log_2 n) no proof exists.

**Proof, lower bound allowing all reuse.** Each line is uniquely represented by its binary subset S of original equations: the coefficient vector on edges is the cut delta(S), and the only two subsets giving the same cut are complements. Their right sides differ by 1. Thus width=|S|(n-|S|), and the final contradiction corresponds to exactly S=V. Binary proof depth D implies all lines at depth d have |S|<=2^d (count the original leaves in the unfolded expression), which gives the depth feasibility condition.

For any proof put s=max over its lines min(|S|,n-|S|). This integer is <=floor(n/2); peak width is s(n-s), as x(n-x) increases for 0<=x<=n/2. Each nonempty original equation has size 1. If 2s<n-s, the first line with subset size at least n-s cannot be formed from the XOR of two earlier small sets of size <=s, since their symmetric difference has size <=2s. Such a large line must appear, at the latest the final contradiction, so s>=ceil(n/3). For the final XOR, the two operands must be complementary subsets, each of size <=2^(D-1); hence both operand sizes are >=n-2^(D-1), which gives the second inequality. This is valid even if earlier lines are reused, or previously summed equations cancel.

**Construction.** With s=s_D, split the n vertices into parts of sizes s and n-s at the final merge. Split the latter into two parts of sizes floor((n-s)/2),ceil((n-s)/2). Because n-s<=2s and n-s<=2^(D-1), both smaller parts have size <=s and <=2^(D-2). Balance the proof trees inside each of these three parts. The first part also has size <=2^(D-1). Every intermediate set inside a small part has size <=s; the only larger set before the root has size n-s and exactly the same cut width as the first part. Depth <=D and peak <=s(n-s). If D=1, the only feasible n>=2 is n=2; merge the two original equations directly. This proves attainment.

Thus for n=2^d the depth-d peak must be n²/4. Exactly one more parallel stage drops it to ceil(n/3)(n-ceil(n/3)), asymptotic 2n²/9, and no later stage improves it. For 64 vertices the depth-six and depth-seven widths are 1024 and 924. At n=7 the optimal unconstrained width is 12, at 21 it is 98, at 27 it is 162. These are exact triangle-branch packing thresholds, not Hamiltonian path counts.

## Exact count of peak-optimal merge trees at n=3k

For the unrestricted-depth optimum s=k, suppress the final binary root of a tree-shaped proof to obtain an unrooted full binary tree of the n labeled original vertices (leaves). Its internal cuts are the same as those of the rooted proof. Its weighted leaf centroid is a vertex, not an edge, since no allowed edge can split the leaves into equal halves. At that centroid all three branch leaf counts are <=n/2, and all allowed cuts have smaller side <=k. Since their total is 3k, each branch has exactly k leaves. Conversely any such three-branch tree has optimal width. The centroid is unique; all cuts inside its branches are <=k. So the number of unordered rooted optimal merge trees (internal inferences commute, no operand ordering) is exactly

    (2n-3) * n! / (3! (k!)^3) * ((2k-3)!!)^3.

Partition the leaves into 3 unordered k-sets, choose a rooted full binary tree on each (with (2k-3)!! choices), join their roots to the centroid, then insert the final binary proof root on any of the 2n-3 unrooted edges. The cases k=1 use (-1)!!=1. A leaf centroid for n=3 is not needed; the central degree-three vertex gives the count 3.

## Audit

516 exact (n,D) comparisons, n=2,...,100, D<=10 with 2^D>=n, using the dynamic program for disjoint proof trees:
F_D(k)=min_{1<=a<k} max(k(n-k),F_(D-1)(a),F_(D-1)(k-a)), with singleton cost n-1 and infeasible entries infinity, allowing earlier-depth trees as well. Every comparison agreed. The arbitrary-reuse lower bound is proved analytically, not inferred from this tree DP.

## Historical roots

- [Depth-optimal marked dyadic sums](https://github.com/eliottcassidy2000/math/commit/be7b65381d235e95d636645bc0ee910e50255211): one physical binary layer has an exact resource price.
- [Exact cut collision lattice](https://github.com/eliottcassidy2000/math/commit/e7bd046e7a4f81e3f934442fad606f4863704615): named vertex subset cut rather than total degree.
- [Maximum fixed-rank affine ideal frontier](https://github.com/eliottcassidy2000/math/commit/5473aae66f87d8bf0c8f5d0d7e103b97b5ae8e37): full affine handling can be replaced by explicit physical pairs under exact constraints.
- [Weil's ordered cycle membership memory](https://github.com/eliottcassidy2000/math/commit/4d02b8adf68667447bde8f8067f44096f8939679) is a sequential comparison; our proof can combine two previous equations in parallel and obtains a different exact cutoff.

Restricted linear XOR proofs only, not general Frege proofs, not a lower bound for arbitrary theorem-proving, and not a solution of the open larger problems.