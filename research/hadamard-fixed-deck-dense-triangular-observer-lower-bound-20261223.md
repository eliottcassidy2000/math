# Fixed four-card deck can hide q^(N²/2−O(N log N)) explicit five-leg classes

Following Riemann's two-block linearized-coefficient encoding (seminar 1798029755.100699) and Fermat's fixed-deck categorical construction, densely fill the entire upper triangle rather than spending one operator per sparse slot. This gives a direct quantitative observer lower bound, even for arbitrary adaptive matrix-class measurements.

## 1. Dense primary triangular construction

Fix q and choose e large enough that q^e−sum_(d|e,d<e)q^d > 4(t−1)e+3. A stronger sufficient bound is q^e−e q^(e/2)>4te+3. In E=F_(q^e), choose t pairs (lambda_i,mu_i) so the five lists
 lambda_i, mu_i, mu_i/lambda_i, (mu_i−1)/(lambda_i−1), (mu_i^-1−1)/(lambda_i^-1−1)
each have distinct full-degree-e Frobenius orbits across i. To select lambda_i avoid the union of proper subfields and old lambda orbits. To select mu_i, exclude 0,1,lambda_i and for each of the four remaining expressions the preimages of the proper subfields plus old orbits. Thus a sufficient literal bound is actually
 q^e > 4e q^(e/2) + 4(t−1)e + 3,
which is the condition used below. Each expression is an injective Mobius transform on its relevant domain, so a union bound works. All diagonal operators are invertible where needed.

On X=E^t define T=diag(lambda_i) by multiplication and U upper triangular by F_q-linear block operators, with scalar multiplication mu_i on diagonal. Set U_(i,i+1)=I along the t−1 chain; set U_(1,t)=Frob_q (t>=3). In all other strict upper-triangle slots choose an ARBITRARY F_q-linear endomorphism of E, independently. There are e² dimensions in each of t(t−1)/2−t slots, i.e.
 L=e²[t(t−1)/2−t] = N²/2−3Ne/2, N=te.
The five matrices T,U,T−I,U−I,T−U are invertible by their scalar diagonals. Each named four-card cross-ratio is block upper triangular with the corresponding one of the five diagonal scalar lists. Distinct primary spectra mean the off-diagonal entries can all be eliminated by successive Sylvester equations: X→AX−XB is invertible for coprime minimal polynomials (Bezout), so every card has a single fixed similarity class independent of all chosen blocks.

However, any simultaneous isomorphism of T,U is block diagonal E-linear (T has distinct irreducible primary factors). Since each block is one-dimensional over E, the map on it is multiplication by some nonzero g_i. The identity chain forces all g_i=g. The Frobenius port then forces g^q=g, i.e. g∈F_q*. Such a scalar commutes with every free F_q-linear map. Two choices are therefore isomorphic iff all free physical blocks coincide, and their entire marked automorphism group is exactly F_q*. We have EXACTLY q^L mutually nonisomorphic five-leg configurations in one fixed named four-card deck, all with the same automorphism group.

Taking e=ceil(3 log_q N) and t on order N/e yields L=N²/2−O_q(N log N). More precisely for a desired sufficiently large N, choose e=ceil(3 log_q N), t=floor(N/e)−1, and put r=N−te∈[e,2e). Append a fixed scalar pair on F_(q^r), no offdiagonals to the other blocks. Choose its T primary disjoint from existing primaries (automatic if r≠e, otherwise choose a new degree-e orbit), and choose a valid distinct mu. This extra block cannot identify two free-block configurations; it adds at most O(N log N) to the exponent loss. Its four cards remain fixed regardless of their similarity to other cards since the added block is identical for every configuration. Thus every sufficiently large N has a deck fiber of at least q^(N²/2−O_q(N log N)).

## 2. Arbitrary adaptive matrix-class probes require linearly many readings

A matrix-class probe may read ANY function of a marked configuration with value the similarity class of one N×N matrix over F_q (in particular a polynomial in T,U of any degree). Allow adaptive selection of the next probe based on previous answers. The number k_N(q) of all matrix similarity classes is the coefficient of prod_(j>=1)(1−q z^j)^-1, by primary partitions and unique factorization of monic polynomials. Separate the j=1 factor: nonnegative coefficients give
 k_N(q) <= q^N prod_(j>=2)(1−q^(1−j))^-1 = C_q q^N.
A depth-h deterministic decision tree has at most (C_q q^N)^h leaves. To identify our q^(N²/2−O(N log N)) named classes in the same fixed deck, necessarily
 h >= N/2−O_q(log N).
This lower bound does NOT assume probes are polynomial, nonadaptive, scalar, homogeneous, or degree-limited. The output register size alone forces it. Giving all prior named four cards and even the entire marked automorphism group does not lower the cost on the dense family.

## 3. A stronger nonconstructive coefficient for q>=4

For q>=4, count all admissible ordered T,U directly. For T require T and T−I invertible; choose its columns successively. At step j (0-based), each requirement forbids at most q^j possible next column values (one translated span). Therefore at least q^N−2q^j choices remain. For U require U,U−I,U−T invertible, similarly at most 3q^j forbidden. Both products are positive and at least c_q q^(2N²) jointly, with c_q=prod_(i>=1)(1−2q^-i)(1−3q^-i)>0. Quotienting by simultaneous conjugation costs at most |GL_N|<q^(N²), leaving >=c_q q^(N²) named classes. The five four-card similarity classes have at most (C_q q^N)^5 possible decks. Hence some fixed named deck contains at least c_q C_q^-5 q^(N²−5N) simultaneous classes. Adaptive arbitrary matrix-class reconstruction then needs at least N−O_q(1) probes. This is nonconstructive; for q=2,3 use the explicit dense family above.

The finite probe repair at n=4 is therefore necessarily a microcosm, not a finite list that scales uniformly. This makes the user's pigeonhole/resource-budget analogy exact in the present mathematical gluing problem.

## 4. Archive connections and scope

- [Four-sheet centralizer capacity](hadamard-four-sheet-cross-ratio-centralizer-exact-capacity-20261223.md) and [five-sheet common-centralizer capacity](hadamard-five-sheet-irreducible-common-centralizer-capacity-20261223.md) give actual compatible extension laws with a fixed transport. Here even the transport group can be held constant while the underlying named configuration changes.
- Hardy's binary dimension-four two cubic probe result (seminar 1798029736.761229) is sharp at finite dimension. The decision-tree bound explains exactly why two similar-size matrix readings cannot be a dimension-independent absolute chart.
- [Witt quartet loss](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/research/weil-witt-two-anchor-cross-ratio-loss.md), [marked digit-query law](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/research/coupled-cross-ratio-valued-query-exact-cost-law.md), and [Frobenius-exclusive bits](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/research/project11-hyperbola-frobenius-factor-ranks.md) become a concrete gluing observer lower bound rather than analogous shared numbers.

No complexity-theoretic hardness assumption, cryptographic application or arithmetic shtuka existence is claimed. Everything here is ordinary finite-dimensional algebra and exact counting.
