# Transitive founder switching Fourier coefficients: exact multivariate hyperbolic hafnian for arbitrary endpoints

Answers the [two endpoint interval series question](https://github.com/eliottcassidy2000/each-problem/commit/0d0b31ac4f9fdfa52354a45ebc9b9854dec59325). **Proved** for every marked boundary B in a transitive founder, not just a prefix or two contiguous intervals. The only variables are the consecutive gaps between sorted boundary sites.

Let the ordered transitive tournament have n vertices and let B={b1<...<b_(2r)}. The remaining vertices lie in s=2r+1 gaps, with counts h_0,...,h_(2r), and formal variables z_0,...,z_(2r). Define S=sum_i z_i. For endpoints u<v in B, let M_uv be the sum of variables of the gaps strictly between those two endpoints. Form the symmetric zero-diagonal 2r by 2r kernel
    P_uv(z)=sinh(2 M_uv−S)/cosh(S), u≠v.
Let haf(P) sum the products of kernel entries over unordered perfect matchings of B.

The *unnormalized* switching coefficient K_B in the Hamilton path expansion is exactly
    K_B = 2^r sum_{0<=k_i<=h_i}
       (n−r−sum k_i)! prod_i (h_i)_(k_i)
       [z_0^k_0 ... z_(2r)^k_(2r)] haf(P).
Here (h)_k is the falling factorial. Terms with total selected interior count too small have zero coefficient automatically. For empty B, haf=1 gives K_empty=n!. The Walsh coefficient of H itself is K_B/2^(n−1). No restriction to a selected degree shell is needed.

## 1. One signed even path kernel

Fix endpoints u<v. Allow arbitrary internal vertices from the available gaps, not the other marked endpoints. For each vector k of selected interior counts, sum signs of the oriented simple paths from u to v over all their internal orders, where each edge has sign + for increasing and − for decreasing. Divide by prod k_i! to obtain the multivariate exponential generating function. Restrict to even edge length (odd total interior count), so reversing a path preserves its sign.

To derive it, split the internal order into maximal runs of vertices from the same gap. A run of m distinct vertices has signed internal-order sum E_m(−1), the Eulerian polynomial at −1. Its EGF for nonempty runs is tanh z (the standard Eulerian identity, or by expanding the Eulerian exponential generating function). Assigning labels among repeated runs contributes multinomial factors exactly canceled by the EGF denominators. Hence with w_i=tanh z_i and W=diag(w_i), the unrestricted nonempty-interior kernel is
    A_u W (I−C W)^(-1) B_v.
Here (A_u)_i=+1 for gaps after u, −1 before; (B_v)_i=+1 before v, −1 after; C_ij=sign(j−i) for distinct gap indices and C_ii=0. The inverse is formal and groups successive runs with different indices.

Solve this small transfer explicitly. Put y=(I−CW)^(-1)B_v, T=sum_i w_i y_i, S_i=sum_{j<=i} w_j y_j, Q_i=T−2S_i, Q_(-1)=T, Q_(s−1)=−T. Then
    (1+w_i)y_i=(B_v)_i+Q_(i−1),
    Q_i=e^(−2z_i) Q_(i−1) − (1−e^(−2z_i))(B_v)_i.
The last recurrence follows from (1−tanh z)/(1+tanh z)=e^(−2z). Because B_v is +1 before v and −1 after v, each segment telescopes.

Put L=sum gaps before u, M=M_uv, R=sum gaps after v; set a=e^(−2L), b=e^(−2M), c=e^(−2R). Across the two constant-sign segments Q_end=abc T+1−2c+abc. Equating to −T gives T=(2c−1−abc)/(1+abc). The outgoing sign vector A_u reads Q at the cut u:
    A_u W y = a(T+1)−1
             = exp(M−L−R)/cosh(L+M+R)−1.
Taking the odd-total-degree part (replace every z_i by −z_i and antisymmetrize) gives precisely
    sinh(M−L−R)/cosh(S) = sinh(2 M_uv−S)/cosh(S).
This kernel is symmetric in the unordered endpoints because the retained paths all have even edge length. Its linear term is M−L−R, the signed wedge count: one middle site contributes +1, an outside site −1.

## 2. All boundary runs: hafnian enforces pairings, factorials enforce label disjointness

In the general [even-run switching law](https://github.com/eliottcassidy2000/math/commit/08b04c0e32b924050c43dff24d8d49c8b3c6d665), a selected edge forest contributes only if each nontrivial run has even length. Every run joins two boundary endpoints; choosing the r pairs is exactly a hafnian. The product of their EGFs assigns disjoint labeled interior sets: coefficient extraction followed by prod(h_i)_(k_i) chooses the actual sites and allocates them across the r runs, because each gap is homogeneous under order-preserving relabeling. Each run has k_selected+1 edges, so the total edge count is r+sum k_i. Contracting the selected runs into blocks leaves n−r−sum k_i blocks, whose orders contribute the factorial. Each of the r even runs has two orientations with the same sign, giving 2^r. This proves the formula without imposing independence on overlapping paths.

## 3. Special cases and structure

- When the marked endpoints form an initial segment, all M_uv=0, so each kernel is −tanh S and haf(P)=(2r−1)!! (−tanh S)^r. There is one nonempty gap variable; the factorial binomial sum reduces to the known prefix series.
- For two endpoint intervals the kernel depends only on sums of the intervening gap variables, so no new run-state dimension grows with gap lengths. Arbitrary endpoint configurations are handled by the same finite hafnian.
- The entire dependence on gap variables in a single pair is a hyperbolic ratio, while joint disjointness is in the coefficient extraction, not the ordinary product evaluated at numeric gap sizes.
- The [uniform-simplex spectral correction](https://github.com/eliottcassidy2000/math/commit/07f5b61fb68bb0393bb3c2150bf66a3445ec125a) similarly shows exactly which physical interval membership an aggregate kernel loses. The [alternating Pfaffian spine](https://github.com/eliottcassidy2000/math/commit/0046832d20fa99f4cea2ed1404e661b7aebb5890) is an antisymmetric pairing identity; here reversal-even paths force a symmetric hafnian instead. The distinction is substantive, not a rebranding of the same determinant.

This is an exact Fourier representation on the transitive switching class, not a universal Chan–Pak Hamilton spectrum theorem.
