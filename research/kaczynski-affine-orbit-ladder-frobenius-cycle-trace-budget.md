# Affine tuple-orbit recurrence, semilinear quotient, and long-cycle trace budget

## Exact orbit geometry
For AGL(d,q) on ordered distinct t-tuples of F_q^d, let A_(t,r) count orbits of affine rank r. Then
    A_(1,0)=1,
    A_(t+1,r)=(q^r−t)A_(t,r)+A_(t,r−1), 0≤r≤d,
with infeasible terms zero. A tuple stabilizer fixes the entire affine span pointwise, so all q^r−t unused span points give separate extensions; points outside form one orbit, increasing rank by one. This is an exact next-rung dictionary. Any measure supported on this group has tuple collision trace at least the total orbit count (each row on an orbit of size m has squared norm ≥1/m); uniform measure attains the bound.

Stable range d≥t−1: q=2 counts at t=1..10 are 1,1,1,2,6,32,248,2960,50864,1252672. q=3 starts 1,1,2,8,66,942; q=5 starts 1,1,4,32,684,29444. These differ from unlabeled tournament counts.

Equivalently the orbit mark is a subspace L of H={c∈F_q^t: sum c_i=0}, the affine relation kernel of the tuple. Distinct points mean no e_i−e_j lies in L, and rank equals codim_H L≤d. Every such subspace is realized by the images of e_i−e_1 in a d-space; equality of named kernels is exactly affine equivalence. For a partition pi of the t labels, equality inside each block forces its difference subspace of dimension t−|pi| into L. Partition-lattice Möbius inversion gives
    a_t=∑_(k=1)^t s(t,k)∑_(r=0)^min(d,k−1) [k−1 choose r]_q,
with signed Stirling numbers of the first kind and Gaussian binomials. The sum of Möbius coefficients on partitions with k blocks is s(t,k). In stable range the fraction of subspaces satisfying all pair-line exclusions tends to 1 for fixed q: at codimension r≥(t−1)/3 the union bound is at most binom(t,2)(q^(t−1−r)−1)/(q^(t−1)−1); smaller ranks are exponentially negligible by the Gaussian exponent r(t−1−r). The total Gaussian sum is within constant factors of q^floor((t−1)^2/4), because the Gaussian product factors are bounded uniformly and middle-rank square decay is summable. Thus log_q a_t=floor((t−1)^2/4)+O(1).

For AΓL(d,p^e) the Galois automorphisms act on the named relation subspaces. Frobenius^j fixes a subspace iff its unique reduced-row-echelon basis has coefficients in F_(p^gcd(e,j)). Affine rank and pair-line exclusions are preserved. Burnside yields exactly
    a_t(AΓL(d,p^e))=(1/e)∑_(j=0)^(e−1) a_t(AGL(d,p^gcd(e,j))).
At q=27, the stable semilinear counts t=1..6 are 1,1,10,456,193146,266024022. At q=125 they are 1,1,44,10272,83251204,2562719369804. This gives an exact Frobenius dictionary for the two charts, not a claim about automatic stabilization of any automorphism tower.

## Marked trace improvement
Let h coordinates be permuted uniformly, and m_j(pi) be the least number of its longest cycles covering j coordinates, 1≤j≤h/2. Set A=(h−j)/j. Then
    Pr[m_j>k]≤exp(−Ak log(Ak)+Ak−1), 1≤k<j.
If the largest k cycles sum to <j, all cycles outside them have length ≤L=floor(j/k) and contain >h−j points. For X_L, the count of vertices in cycles of length ≤L, factorial moments of uniform permutation cycle counts imply
    E z^X_L ≤ exp(∑_(i≤L)(z^i−1)/i), z≥1.
To prove it expand z^(i C_i) in binomial coefficients and use E∏binom(C_i,b_i)=∏1/(i^b_i b_i!) when ∑i b_i≤h and zero otherwise, by disjoint named cycles. Set z=exp(theta/L); the sum ≤e^theta−1 by the exponential series and ∑ i^(r−1)≤L^r. Chernoff with theta=log((h−j)/L) gives the claimed decreasing tail at u≥Ak≥1. Exact integer partitions of the cycle type, weighted by h!/∏i^(C_i) C_i!, checked 245 profiles over h=8,10,12,16,24,32.

For positive-definite tuple-action trace T_t, suppose the commuting-half square-trace inequality
    T_(t+j)(nu*nu) ≤ E_pi T_(t+j)(nu,pi)^2
holds for h=floor((t+j)/2). The twisted trace is ≤n^m_j T_t: keep one named point per selected cycle, and the remaining ≤t tuple entries use a lower-level twisted trace bounded by positivity. Therefore
    T_(t+j)(nu*nu) ≤ n² T_t²[1+(j−1)exp(n^(2j/(h−j))−1)].
Indeed E n^(2m_j)≤n²∑_(k=0)^(j−1)n^(2k)Pr(m_j>k); every k≥1 term is at most exp(R−1), since u(1+log R−log u)≤R for u=Ak and R=n^(2/A). In the initial polylogarithmic range j=O(t log t/log n), this removes the harmonic factor log h from the main cycle exponent of the cycle-count bound (the two powers n^(2j/(h−j)) and n^(2j/h) differ by 1+o(1) when t is polylogarithmic). It is not a uniform improvement at all linear-size rungs or a polynomial-diameter proof.

Also improve the crude initial connected tuple walk: N is number of tuples; choose shortest paths in its connected underlying Schreier graph. For centered norm-one f, 2N=∑_(x,y)|f(x)−f(y)|²≤N³∑_edges |df|². Give identity probability 1/2 and split the rest among the other generators. The squared-norm variance identity then yields centered squared-norm contraction gap at least 1/(2|S|N²). Consequently O(|S|N² log N) steps suffice for collision trace at most 2 instead of the more generous N^4 bound. The worst-case exponent order is unchanged.

The recurrence directly retains named affine rank; the trace lemma retains actual long cycle lengths rather than their total count. Archive bridges: [rooted orbit entry charge](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-orbit-entry-charge/README.md), [prime-clock time tomography](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-clock-time-tomography/README.md), and [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md). These are standalone orbit and mixing estimates.