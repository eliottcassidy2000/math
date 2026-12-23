# Near-conference mincut selector: tolerate nearly k/2 surplus faces, and allow nonuniform pair deficits

Improve the previous [near-conference exact minimum-cut decoder](hadamard-erdos151-near-conference-omission-mincut-decoder-20261223.md) by keeping named local cut sizes, not just connectivity of the local graph after removal. Concurrent Fermat/Hardy/Riemann work gives much sharper **information distance** for exact conference colorings. This result instead decodes actual possibly NONconference palettes with controlled deviation of the omission codegrees.

Let n=4k+1, M0=n(n-1)(n-5)/24, O omitted triples with |O|=M0+t, t>=0. Write c_ij for omission codegree, lambda=k-1. Define two measured scalars
  delta=max_(i<j)(lambda-c_ij)_+,
  A=max_i sum_(j!=i)|c_ij-lambda|.
No requirement that every pair has at least lambda omissions, and no given underlying design. Put
  a=k-1-delta-t,
  L=2sqrt(2t)+sqrt(n+16t+4A),
  P0=(a+1)(k-sqrt(2t)/2).

**Theorem.** If a>t, P0>=max(4L^2,4a), and 2k-2sqrt(2t)>L, then the graph on unordered pair-addresses built by replacing each omitted triangle with its three pair-address edges gives an exact polynomial-time selector test: compute a global minimum nontrivial cut, reject if >2t, otherwise read colors from the cut and verify allowed triangles. If there exists a selector, it is unique up to complement and EVERY minimum cut recovers it.

For the useful special case c_ij>=lambda, A<=3t. For EVERY k>=400 and integer 0<=t< (k-1)/2, the displayed hypotheses hold (take delta=0,L<=2sqrt(2t)+sqrt(n+28t)). Thus the earlier surplus rule t<=k/16 improves to almost k/2, with the same algorithm. Asymptotically if t and delta are O(k), 2t+delta<k-1 and A=o(k^2) with a=Omega(k), these conditions hold. In particular nonuniform deviations of order o(k) per pair are allowed via A=o(k^2), delta=o(k) and t<(1/2-eta)k.

## 1. Same exact Seidel budget, generalized omission profile

If a selector exists, Goodman gives b+sum_i e_i^2/2=t where b omitted faces are not mono and e_i=d_i-2k. Its actual mono-codegree h_ij>=lambda-delta-t. Write E_ij=h_ij-lambda and E_ii=0. Since each nonmono omitted face contributes two lost pair incidences in a row through any of its points, ||E||<=A+2t. With sign matrix S, row sums s_i=2e_i and D_s diagonal, the unchanged exact identity is S^2=nI-J-D_s S-S D_s+4E. Solving the operator-norm inequality gives ||S||<=L above. Full red and blue vertex graphs are connected: in a smaller component of size <=n/2, the corresponding Seidel Rayleigh quotient has magnitude >=2k-2sqrt(2t)>L.

## 2. The local-cut lower bound is a, rather than just a degree argument after deletions

For a vertex v and a color, consider the graph on its neighbors in that color, with edges exactly the same color (so triangles through v). Its min degree >=a, and its size d>=2k-sqrt(2t). Consider any nontrivial partition, smaller shore s<=d/2.

If s<=a, its cut contains >=s(a-s+1)>=a edges by degree minus inside-neighbor count.

If s>=a+1, use the actual Seidel operator bound on the two disjoint indicator vectors. The number of crossing same-color edges is >=(s(d-s)-L sqrt(s(d-s)))/2. Here s(d-s)>=P0. By P0>=4L^2 this is >=P0/4>=a. This is the large-shore price supplied by the common spectral frame, and handles all cuts where a bare minimum-degree argument would fail.

Therefore EVERY local same-color neighbor graph has edge connectivity >=a>t. Delete any t actual mono triangles globally: at each vertex each triangle deletion removes at most one edge from its same-color neighbor graph. All local links remain connected. As in the previous decoder, their named connectivity together with connectivity of the full vertex graph means the pair-address mono triangle graph retains precisely the two color components, with no isolated pair.

The genuine selector splits b<=t omission triples. Any mincut splits at most t omitted triples if one exists; deleting those splits deletes at most t true mono triples and cannot split either of their surviving color components. Since a cut is nontrivial it must coincide with the genuine selector. This proves the promised test and uniqueness, even without any exact regularity or conference structure.

## 3. Uniform finite special case

If every c_ij>=lambda then A<=3t since total excess over all unordered pairs is 3t. For k>=400 and integer t<(k-1)/2, we get a=k-1-t>t, a+1>=k/2 and sqrt(2t)<=sqrt k. Thus P0 >= (k/2)(k-sqrt(k)/2). For k>=400,
 L <= (2+sqrt(18+1/k))sqrt k,
 4L^2 <= 156.0... k < (k/2)(k-sqrt k/2) = at least 195 k.
Also P0>=4a, and 2k-2sqrt k > L. (The rounded constant 156 can be replaced safely by157.) Exact evaluation for integer k400,...,10000 at worst t=floor((k-2)/2) confirmed all cut inequalities (minimum P0-4L^2 exceeded 16000).

## Archive connections and boundary

- [Original near-conference Seidel defect decoder](hadamard-erdos151-near-conference-omission-mincut-decoder-20261223.md): t-cost Goodman budget and exact operator frame.
- Fermat/Hardy conference omission erasure and second-cut bounds in the current seminar: the local named cut is stronger than merely asking for connected neighborhoods. Here the Rayleigh estimate makes the cut proof robust to nonconference degree and codegree errors.
- [Three-residual marked block gluing](hadamard-erdos151-three-residual-block-dumbbell-frontier-20261223.md): removing a boundary mark must not erase the connectivity on the actual named variables.
- [Gauss shared-prime cube/Petersen incidence](https://github.com/eliottcassidy2000/math/commit/bd65f112cde2a28c4d62c05eb0764a2ba3280dd8): the matrix condition controls the same physical labels as the cut, rather than comparing unmatched spectra.

The additional noisy conference code-distance work concerns information-theoretic recovery of exact conference supports. Our model is a different decision question: arbitrary allowed palettes with a small measured Goodman surplus, potentially nonregular selectors, decoded by a simple polynomial graph cut. No unrestricted #151 solution is claimed.
