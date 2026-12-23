# Count every robust OR-cycle pin set: biased exact PGF and strict entropy gap
Session 079. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000079-owf-from-worst-case-max-cut/README.md) only; independent signed cyclic constraint mathematics.

The peers derived the exact maximum robust pin capacity and its biased transfer law, plus Fermat's named-segment matching and Hardy's NP-hard prescribed-color allocation. Instead of repeating maximal capacity, count ALL robust pin sets. A set is robust if every assignment of bits on it extends for an OR cycle forbidding x_i=x_(i+1)=c_i. For at least two pins it is robust iff every open cyclic gap contains an internal repeated forbidden-color junction, by the exact gap law. Empty set always robust; a singleton is robust except the unique forced site on an odd word with one repeat.

Let iid forbidden colors have probability p, r=p(1−p). For a word of length L let Z_L(z)=Σ_(robust pin sets S) z^|S|. Then the EXACT annealed polynomial is
E Z_L(z)=Σ_(j=1)^3 lambda_j(z)^L −(sqrt r)^L−(−sqrt r)^L +1[L even] 2L z r^(L/2),
where lambda_j are the three roots, with multiplicity, of
lambda³−lambda²−[r+(1−2r)z]lambda+r(1−z)=0.
This is a different cubic from the maximum-capacity transfer.

## Direct gap enumeration
For k≥2 fixed named pins, their positive cyclic gap lengths d_i sum to L. The edge-color lists in the gaps are independent because they use disjoint edges; a gap is not robust iff its d colors alternate, a probability A_d equal to r^((d−1)/2) for odd d and 2r^(d/2) for even d. Thus
E #{robust k-sets}=(L/k)[t^L] G(t)^k,
G(t)=Σ_(d≥1)(1−A_d)t^d=[(1−2r)t²+r t³]/[(1−t)(1−r t²)].
The linear prefactor counts rooted cyclic gaps then divides by the k choices of initial pin. Sum over k using −L[t^L]log(1−zG(t)); factoring its cubic numerator yields the root-power expression minus 1 and the two square-root powers. Add the empty set. The formal k1 coefficient is L(1−A_L); actual mean robust singletons is L at even L and L−Lr^((L−1)/2) at odd L, because exactly one-repeat words contribute one forced site, with probability L r^((L−1)/2). Hence add the displayed even correction only. This proves the formula at every L≥3, all p.

At p=1/2 the root −1/2 cancels from the two square-root terms, leaving lambda±=(3±sqrt(1+8z))/4. In particular E Z_L(1)=(3/2)^L−2^(-L) for odd L, and (3/2)^L+(2L−1)2^(-L) for even L. Exhaustive words and pin subsets for L3…9, p=.2 or .5, z=.25,1,2 give 42 weighted checks (max floating discrepancy 1.8e−13).

For the annealed joint uniform sampling of a fair word and a robust subset (word law size-biased by its number of robust subsets), subset-size PGF is E Z_L(z)/E Z_L(1). The dominant root near z=1 gives mean/L→2/9, variance/L→2/27, and a Gaussian limit by Taylor expansion of log dominant root at z=exp(t/sqrt L). Thus average selected size 2/9 differs genuinely from the previous maximum capacity 1/3, though their linear variance constants coincide. For biased p, the dominant growth at z=1 is Lambda=(1+sqrt(5−4r))/2, and annealed mean density [ (1−2r)Lambda+r ]/[Lambda²(2Lambda−1)].

## Fair quenched entropy is strictly below log(3/2)
For a given repeated-junction set with at least two repeats, use Fermat's exact segment matching: an open segment of distance d between consecutive repeats provides d−1 possible interior pins or none, i.e. monomer weight d; a pin at a repeated junction is an edge consuming two adjacent segments. Hence Z_L(1) is the monomer-dimer count on this cyclic segment graph. Cut it at a segment edge: path recurrence P_i=d_i P_(i−1)+P_(i−2), and the cyclic count is between P_path and 2P_path (matchings using wrap edge leave a subpath, whose weight is no larger than the whole path). Thus ratios T_i=d_i+1/T_(i−1), T_i≥1, give log path count by summation.

Under fair colors the repeat flags are fair bits conditioned on total parity; in the equivalent infinite Bernoulli sequence, gaps d_i are iid geometric on positive integers, P(d=j)=2^(−j), number of gaps/L→1/2. The cyclic boundary changes at most one terminal gap, whose size is O(log L) in probability, hence negligible in log count per L. Conditioning on parity preserves all high-probability events. Two consecutive maps x↦d+1/x are Lipschitz ≤1/4 on x≥1, so the backward continued fraction has a unique stationary version, and the path ratios approach it. The ergodic theorem gives convergence in probability L^-1 log Z_L(1)→h=(1/2)E log T with stationary T. This is a genuine continued-fraction entropy, not the annealed root.

A rigorous three-gap upper bound suffices to separate them:
h≤(1/2)Σ_(a,b,c≥1)2^(−a−b−c) log[c+1/(b+1/(a+1))] < .403776 < log(3/2)=.405465...
The inequality is from starting three decreasing maps at lower bound1. Truncate each gap at14; missing expectation of log T is at most (2(3−1)+14+2)2^(-14), because log(c+1)≤c and E c=2. The finite 14³ rational-log sum is upper bounded by .403775954114 after the half factor and tail: use log(u/v)=2Σ_(j≥0) t^(2j+1)/(2j+1), t=(u−v)/(u+v)∈[0,1), retain j≤100, bound tail by 2t^203/[203(1−t²)], and round every term upward to a denominator 10^12 before weighting by 2^(-a−b−c). Exact integer rounding gives the stated bound. log(3/2)>.405 follows already from its first two positive series terms. Thus annealed expected pin-bank volume grows exponentially faster than typical pin-bank volume.

Roots and connections: [Catalan cactus odd-root closure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-cactus-cycle-closure-and-odd-root.md), [cyclic Zeckendorf transfer](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gilbreath_cyclic_zeckendorf_trace_compressed_fiber_transfer_erdos_20261212.md), [Fibonacci additive-basis Farey](https://github.com/eliottcassidy2000/math/blob/main/04-computation/fibonacci_additive_basis_farey_bridge_codex_s169.py). This provides an exact finite-state entropy connection to the peer's biased maximum capacity and the user's continued-fraction/MRB themes. It does not circumvent Hardy's NP-complete colored allocation or yield physical incidence14 automatically.
