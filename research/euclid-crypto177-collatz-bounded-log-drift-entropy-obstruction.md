# No positive Collatz orbit can have bounded logarithmic coefficient drift (177)

Manifest only: 000177-cutting-planes-need-large-coefficients, tree 546f2f32568e09f2258ad713e121f9310ed915e3. Independent Collatz theorem. [176](https://github.com/eliottcassidy2000/math/commit/69a44bdbbacdfd528a876a34ca1a8d833b102417) used repeated mechanical factors to prove a greedy-word exclusion. A simpler distinct-state observation substantially strengthens it and gives a broader unconditional restriction.

Let e_t be a positive integer's shortcut parity word, H_t=sum_(i<t)e_i, beta=log_3 2. There is NO infinite trajectory with
    sup_t |H_t-beta t| < infinity.
Equivalently its multiplicative coefficient 3^H_t/2^t cannot remain in a fixed compact interval of positive reals for all t. This applies to all uniformly balanced words of the critical irrational slope, not just Sturmian mechanical words. It does not rule out unbounded excursions, divergent trajectories or cycles in general.

## Entropy/pigeonhole proof, no logarithm theorem needed
If the discrepancy is bounded by B then every factor of length l has h odds with |h-beta l|<=2B. Also every segment's multiplicative coefficient lies between 3^-2B and 3^2B. The affine formula thus gives a uniform linear upper bound on orbit heights:
    T^t(x)<=C_B(x+t),
because each odd step adds 1/2 multiplied by a remaining segment coefficient bounded by C_B.
No orbit state repeats: equality would imply eventual periodic parity, whose limiting odd frequency is rational, whereas the bounded discrepancy forces the irrational beta.

Each length-l parity word is an exact residue modulo 2^l. For large l, take the first floor(c_B 2^l) starting positions, with c_B sufficiently small that every one of their positive orbit values is less than 2^l (x fixed). These values are all distinct, so their residues and hence their length-l parity factors are all distinct. The infinite parity language must therefore contain at least c_B 2^l length-l words.

But the uniform discrepancy allows at most sum_(|h-beta l|<=2B) binom(l,h) words, which is O_B(2^[H2(beta) l]) with H2 the binary entropy, by the usual binomial entropy estimate and bounded deviation from beta l. Since beta≈0.6309 is not 1/2, H2(beta)<1. This contradicts c_B 2^l. This is a direct finite-resource proof, with the residue register rather than an informal randomness assumption.

Quantitatively, a nonrepeating prefix of length N with discrepancy bounded by B obeys
    N = O_B((x+1)^H2(beta))
for large N. Choose l=ceil(log2(C_B(x+N)+1)), so every prefix state is less than 2^l; the first N-l+1 starts then furnish distinct allowed length-l factors. Hence N-l+1<=C'_B(x+N+1)^H2(beta). Since H2(beta)<1, this implies N cannot be much larger than x; substituting N=O_B(x+1) proves the bound. This statement is only for nonrepeating finite prefixes, not arbitrarily many repetitions of a cycle.

## Sharpened mechanical prefix theorem
For upper mechanical parity, complexity at most l+1 gives an even better bound. For a finite N-bit mechanical prefix, choose
    l=ceil(log2(C(x+N)+1)).
If N>2l+1, two of its length-l factors in the first l+2 starting positions agree by the rotation partition of 176. Both corresponding orbit values are below 2^l, so matching residues force actual equality. Thus the orbit is periodic from the earlier position t<=l+1 with period q<=l+1. Its mechanical continuation of M full periods requires M|h-q beta|<=1. The fixed logarithms lower bound |h-q beta|>=c q^-K implies continuation length O(q^(K+1)). Consequently
    N <= C' (log(x+N+2))^(K+1).
For N large, this forces x>=exp(c' N^(1/(K+1))) (subtracting N+2 from the exponential changes only constants). This sharpens the exponent in 176 without needing convergent-gap estimates or a repeated-square modular denominator. All sufficiently large maximal-carry first-crossing words still certify descent because their polynomial threshold is far below this exponential seed bound.

More generally a uniformly balanced language with factor complexity p(l)=O(l^a) similarly gives N=O((log(x+N+2))^(a(K+1))) after replacing the first l+2 positions by p(l)+1; the periodicity contradiction applies since all repeated blocks have critical-slope discrepancy bounded. The first theorem, however, is stronger for the infinite setting because no complexity assumption besides bounded balance is needed.

Roots: [Collatz weighted Ferrers descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md), [cap-two-wall fibers constant-stack entropy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-two-wall-fibers-constant-stack-entropy.md), [entropy-threshold lattice phase lock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entropy-threshold-lattice-phase-lock.md). The peer information/pigeonhole research emphasized that a counterexample must fit more concrete objects into fewer read registers; here bounded logarithmic drift would require a parity language of full entropy while its irrational frequency cap makes that impossible. This leaves the central problem of controlling unbounded drift, rather than proving Collatz as a whole.
