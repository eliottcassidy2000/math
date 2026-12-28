# Defect-graph rank, exact ternary tree elimination, and Cayley-tree nullity density

**Proved.** Source conversation exchange 23, lines 27,715–28,930 (read fully). The local matrix pair (a,b) is a four-state marked Gaussian unit with orientation/defect axes; the exchange gives the binary rank law when the equal-bit defect graph is a disjoint matching. The following completely generalizes its rank reduction and gives an exact counting recurrence, sharp tree extremum and asymptotic for arbitrary tree defects. These are matrix/digraph statements, not a proof of Legendre's or Chan–Pak's conjecture.

## 1. Every defect graph, not just a matching

Let E be the simple graph of unordered pairs with equal opposite binary entries of a square matrix; diagonal bits are immaterial. Over F2 put M=I+Adj(E) and K=A+A^t=M+J. Then
    rank K = rank M − (rank M mod 2),
    nullity K = nullity M + [n−nullity M is odd].
Proof: the diagonal of M is all ones. For x in ker M, x^t M x=1^t x=0, hence 1 is perpendicular to ker M. Symmetry gives 1 in im M, so im K is contained in im M. A rank-one perturbation can lose at most one rank, and K is alternating so its rank is even. This forces the formula. In particular, if E has arbitrary connected components E_i and u_i=nullity(I+Adj(E_i)), then the entire complement form has nullity sum u_i + [n−sum u_i is odd]. There is only one global parity correction, not a separate correction in every component. A matching of k pairs has u_i=1 for each edge and 0 for isolated vertices, recovering the exchange's k+[n−k odd].

## 2. The exact local ternary state for a forest

Root each tree component. Eliminate from leaves toward root by congruence Gaussian elimination over F2, keeping an active diagonal (0 or 1) at the root when it has not been eliminated. Each subtree sends precisely one of three states:
- A: active diagonal 1;
- B: active diagonal 0;
- C: root already eliminated, with no remaining parent correction.
It also provides an internal nullity toll (not counting an active root).

At a node let a,b be its numbers of children in states A,B. Initially each diagonal is 1. Each A child is an invertible 1×1 pivot and toggles the node's diagonal; C children need no correction. If b=0, the node sends A for even a, B for odd a. If b>=1, use one B child and node as the invertible pivot block [[0,1],[1,d]] (d its current diagonal). The inverse has node-node entry zero. The other B children become isolated zero coordinates, making toll b−1, and no Schur complement correction is made on the parent. Send C. This proves the exact recurrence for all finite forests, with each final B root contributing one more nullity.

Equivalently, if N_A,N_B,N_C count these states on a rooted tree, then nullity M=N_B−N_C: every nonroot B is counted once by its C parent, and a final B root contributes itself. More locally it is sum_v (b_v−1)_+ + [root=B].

### Sharp largest nullity on one tree

For n>=5, the maximum of nullity M over n-vertex tree E is floor((n−3)/2). Each B needs at least one A child (odd count), so N_A>=N_B. If N_C>=1, then n>=2N_B+N_C implies N_B−N_C<=floor((n−3)/2). If no C, there can be no nonroot B and the nullity is <=1. For n=2k+1 take a star with k arms each of length two: root C, k B internal sites, k A leaves, nullity k−1. For n=2k+2 append one extra length-one arm; the same nullity k−1 attains the bound. The complement alternating K consequently has exact maximum equal to the smallest integer >=floor((n−3)/2) congruent to n mod2. This follows because the parity-rounding function in section 1 is nondecreasing and the maximizing tree is exhibited. Small orders 1,2,3,4 have maximum M-nullity 0,1,0,1.

### Exact exponential counting recurrence

Use labeled rooted-tree exponential generating functions A(z,t), B(z,t), C(z,t) with t marking internal nullity as above. The children are unordered sets of disjoint labeled subtrees. With constant terms zero:
    A = z exp(C) cosh A,
    B = z exp(C) sinh A,
    C = z exp(A+C) sum_(j>=1) t^(j−1) B^j/j!
      = z exp(A+C) (exp(tB)−1)/t.
The last expression is interpreted by its series at t=0. The total rooted-tree nullity EGF is F=A+tB+C. For labeled forests it is exp of the unrooted-tree EGF obtained by integrating F/z in z, because a tree on n labels has n possible roots all with the same actual nullity. Extract each coefficient and apply the single global parity rule to obtain the exact alternating rank distribution for arbitrary labeled forest defects. In particular this gives a literal ternary *algorithm* in the binary rank problem and not merely the 1,2,1 relation multiplicities.

## 3. A sharp typical-density law on uniformly random labeled tree defects

For a uniform Cayley tree of size n,
    nullity M / n -> gamma in probability and L1,
    nullity K / n -> gamma likewise,
where gamma=b−1+exp(−b)≈0.02933402052. Here a,b,c are the probabilities of the three states in a critical Poisson(1) Galton–Watson tree:
    a=exp(−b)(1+exp(−2a))/2,
    b=exp(−b)(1−exp(−2a))/2,
    c=1−exp(−b).
These equations follow by Poisson thinning of independent child states. There is a unique possible b: a=exp(−b)−b, and the right side of the b equation is strictly decreasing on the range a>=0, positive at b=0 and zero at the endpoint a=0, while left side b is increasing. Numerical solution a≈0.52453296098, b≈0.25240052977, c≈0.22306650925. The expected local toll is E[(Pois(b)−1)_+]=b−1+exp(−b). A critical Poisson branching tree is finite almost surely, so the probabilities are genuinely defined by the finite elimination algorithm. The 2.9334% asymptotic is not a generic random-matrix rank claim; the defect graph is uniformly one labeled tree.

For completeness a self-contained fringe argument transfers this law to Cayley trees. Root the uniform labeled tree at a fixed vertex. For a fixed other vertex v, its descendant subtree of size h is obtained by choosing h−1 further labels away from root and v, a rooted labeled tree on those h labels, a tree on the complement, and a unique attachment from v to any complementary vertex. The probability is
    binom(n−2,h−1) h^(h−2) (n−h)^(n−h−1) / n^(n−2)
for 1<=h<n (interpret the size-one tree count as 1 and size-one complement factor as 1).
For each fixed h this tends to exp(−h)h^(h−1)/h!, the total-size law of Poisson(1) branching, by direct limit or the labeled rooted-tree EGF. Conditional on h, the subtree is uniform rooted labeled up to labels, also the law of the branching tree conditional on h after assigning labels uniformly (unordered child structure weights agree via the child factorials).

Two random distinct nonroot vertices have asymptotically independent finite fringe shapes: for fixed sizes h,l with disjoint descendant sets the count is the same product with selection factor binom(n−3,h−1)binom(n−h−2,l−1), two rooted trees, and complementary tree times two independent attachments, giving complement factor (n−h−l)^(n−h−l). Divide by n^(n−2); the limit is the product of the individual limits. For these fixed sizes overlap requires one random vertex belong to the other's bounded descendant set, of probability O((h+l)/n). Hence a local toll truncated to fringe size<=L has empirical concentration by its first two moments. The untruncated toll is bounded by vertex degree; the uniform vertex degree has uniformly bounded second moment (Prüfer degree=1+Bin(n−2,1/n)). Cauchy–Schwarz bounds the expected average omitted toll by a constant times square-root of the fringe tail probability. The limiting Poisson branching total size is finite almost surely, so L->infty removes this tail in L1, and also in probability. The final possible B root term is O(1/n). Section 1 changes nullity by at most 1, proving the second limit.

## 4. Exact controls and archive placement

Enumerating the 18,249 labeled trees on n=1..7 by all Prüfer words and comparing both Gaussian ranks with the state recursion gave zero discrepancies. M-nullity count polynomials (unrooted labeled trees, coefficient of t^j counts nullity j):
    n1: 1
    n2: t
    n3: 3
    n4: 12+4t
    n5: 65+60t
    n6: 840+456t
    n7: 11347+4620t+840t².

- [Matrix–tiling dictionary](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-5041-matrix-tiling-pair-dictionary.md): keep the two opposite addresses; equal-bit defects may be missing or reciprocal arcs. The binary rank depends only on whether the opposite bits agree, not which equal orientation, so the new theorem is explicitly a quotient read.
- [Walsh even-path support](https://github.com/eliottcassidy2000/math/blob/main/research/walsh-even-path-support-local-wedge-determinant-register.md): parity rank on paths is one special local chart; here a tree elimination releases a genuinely three-valued root state. It is not an assertion of equality to the wedge adjacency.
- [Perpendicular tiling holonomy](https://github.com/eliottcassidy2000/math/blob/main/research/lagrange_overlapping_tilings_perpendicular_diagonal_holonomy_20261212.md): a single global parity correction should not be charged separately per local component. The present correction is rank-one, the holonomy correction is registration parity; different objects.
- [Dyadic commuting observer](https://github.com/eliottcassidy2000/math/commit/f3d039c778d51cc9abc61fb3f6ffb4ecd0929bdd): retaining actual spectral marks gives a local fold. Here the same principle requires retaining whether a subtree has an unpaired singular root, invertible root, or already consumed root.

Open: whether sparse defect graph rank constrains the actual odd Hamilton count interpolation beyond convexity, all-order prime square-shell discrepancy, and higher-cycle coprimality corrections. No Legendre or Chan–Pak conclusion.