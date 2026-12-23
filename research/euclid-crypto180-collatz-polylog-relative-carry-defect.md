# Inverse-polylog relative carry defect required for a failed Collatz first crossing (180)

Manifest only: 000180-mapping-class-conjugacy-gi-equivalent, tree 3bc9cf329a97af65db5b3ffdf016a92f236523c3. Independent Collatz research. [179](https://github.com/eliottcassidy2000/math/commit/44e68de6e6a8d76cb497ca0e2b6176387cc6e059) excluded a growing Hamming ball around the sharp greedy first-crossing word. Preserve the NAMED odd indices, rather than only raw bit Hamming distance, to gain an enormous asymptotic improvement in the carry-neighborhood restriction.

Let alpha=log_2 3,beta=1/alpha and choose effective K,c>0 with |q beta-p|>=c q^-K as in 176/177. At the first coefficient crossing after h odd steps, L=floor(h alpha)+1, every word has odd addresses t_j<=g_j=floor((j-1)alpha). Its normalized carry defect is
     E=(Cmax-C)/3^h
       =(1/3) sum_j 2^-{(j-1)alpha}(1-2^-(g_j-t_j)).
Then for all sufficiently large h, any positive starting integer x which actually fails to descend at this crossing must satisfy
      E >= c1 h/(log h)^(K+1).
Equivalently its carry is separated from the sharp formal maximum by a relative inverse-polylogarithmic gap (Cmax/3^h~h/(6 log2)). The previous polynomial-in-h excluded neighborhood is thereby strengthened to a nearly linear number of displaced named odd addresses.

## Stationary odd-index blocks keep the start small
Failure implies x <= B_h=O(h^(K+1)), as before. Let A_t=3^H_t/2^t. For every proper prefix t<L the first-crossing definition gives A_t>=1. The normalized affine formula is
    T^t(x)=A_t [ x + sum_(i<t) e_i/(2 A_(i+1)) ].
If t<L, all denominators in this sum are >=1, so T^t(x)<=A_t(x+t/2). This bound depends on the coefficient at the CURRENT marked state, not the maximum coefficient attained earlier. Earlier huge ascents cannot contaminate the estimate after a return to the greedy wall.

Call odd index j stationary if t_j=g_j. At its zero-based time t_j, precisely j-1 odds occurred, so
    A_(t_j)=3^(j-1)/2^g_j=2^({(j-1)alpha})<2.
Hence the actual marked start at ANY stationary odd index satisfies y<=2x+L=O(h^(K+1)), regardless of preceding displaced runs.

A run of r consecutive stationary odd indices has the exact mechanical parity factor between its first and last odd address, including those odds. Its length M>=r. By the arbitrary-intercept mechanical factor barrier of 177,
     M <= C (log(y+M+2))^(K+1) = O((log h)^(K+1)).
Thus no failed first-crossing word can have more than O((log h)^(K+1)) consecutive stationary odd indices. This is an actual local exclusion, not a restriction on average drift alone.

## Counting mandatory defects
Let s be the number of nonstationary odd indices. They separate the h-s stationary indices into at most s+1 runs. The bound above gives
   h-s <= (s+1) C(log h)^(K+1),
and hence s>=c2 h/(log h)^(K+1) for large h. Each such displaced index contributes at least 1/12 to E, proving the assertion.

The point of using named indices is that a single parity edit can shift the numbering of all subsequent odd visits, so raw bit Hamming distance is not the right measure of carry loss. Conversely, once an odd index is again exactly on the mechanical address, the normalized height formula resets the polynomial starting-height bound. This is a discrete version of a first-hit collar that cannot be replaced by a shared later vertex or a maximum-height statistic.

Roots: [Collatz weighted Ferrers carry descent certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md), [entering-line renewal memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entering-line-renewal-memory-incidence-diagonal-removal.md), [binary collar diameter and common-wheel obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-collar-diameter-and-common-wheel-obstruction.md). Peer Gilbreath first-hit vs moving window obstruction likewise needs a preserved named boundary. A proof of all Collatz would need to handle the remaining positive-density or sparse-but-systematic displaced families; the current result does not claim that.
