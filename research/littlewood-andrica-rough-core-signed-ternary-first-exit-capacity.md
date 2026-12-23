# Rank-free rough-triprime signed exit dictionary: exact ternary-tree leaf capacity

Complementing Fermat's maximum principle and Shannon's pair-transport metric, there is a concrete **signed first-exit register** for any actual rough factor incidence. It applies to rank-deficient carriers and does not require an inverse Gram basis. It turns the user's ternary-tree intuition into an exact finite-capacity condition.

## Centered logs and the ternary complement graph

Consider squarefree rough triprimes in (P,P+H), H≤2√P+1, factors >y=P^(1/4)√log P. All factor primes are ≤B=(P+H)/y². Set z_i=log q_i−log(P(P+H))/6 and ε=log(1+H/P). Every product triple has log residual in [−ε/2,ε/2]. Distinct odd labels have log spacing at least δ=log(B/(B−2)).

For each label x with a transverse triple (a_1,a_2,a_3), choose three distinct incident triples (x,a_j,b_j). In a cubic-regular linear carrier these are exactly its three incident triples. The a_j together form an actual fourth product triple. Linearity makes the three complement labels b_j distinct. Set such x as interior I, every other label as boundary Z. If multiple transversals are available, choose just one per interior; no uniqueness assumption. Subtract the transversal equation from the sum of the three x equations:

    z_x + (z_b1+z_b2+z_b3)/3 = e_x,   |e_x|≤ 2ε/3.

Use the directed transition graph x→b_1,b_2,b_3 at equal probabilities 1/3, absorbing at Z. This is a real first-hit construction: the tree vertices are the prime factor labels, not anonymous abstract branches.

## Transience is forced by actual primes

For any interior x, set s=-sign(z_x) (if zero, either sign). The three distinct values s z_bj have mean within 2ε/3 of |z_x| and adjacent ordered gaps at least δ. Their maximum is at least mean+δ. Thus at least one complement has

    |z_bj| ≥ |z_x| + δ−2ε/3.

At our rough cutoff δ≫log P/√P and ε≪1/√P, so this is a strict increase for sufficiently large P. No nonempty closed subset of interiors is possible: take its maximal |z|. Every interior can reach the boundary along a strictly increasing path of length ≤ total label count. The finite Markov chain is transient, with finite mean first-exit time τ_x. For example after every block of v steps absorption has conditional probability at least 3^(−v), if v is the label count. Nothing assumes independent signs of prime gaps.

## Exact signed exit and repeated-address obstruction

For each boundary label j define the rational signed exit register

    h_x(j) = E_x[ (−1)^τ 1{exit label j} ].

For a boundary starting vertex τ=0, h_j=e_j. Optional stopping of the finite transition recurrence (or the Neumann series for its transient matrix) gives

    z_x = Σ_(j∈Z) h_x(j) z_j
          + E_x[Σ_(t<τ) (−1)^t e_(X_t)].

The second term has absolute value ≤(2ε/3) E_x τ. In particular, whenever h_x=h_y for distinct labels,

    δ ≤ (2ε/3)(E_x τ + E_y τ).

So equal signed exit receipts demand mean first-exit times summing to at least 3δ/(2ε)=(3/2+o(1))log P. A bounded-depth repeated receipt is an arithmetic impossibility, even when incidence is rank deficient and all prime-factor labels are otherwise consistent.

More generally with boundary maximum H_Z=max_(j∈Z)|z_j|,

    δ ≤ H_Z ||h_x−h_y||_1 +(2ε/3)(E_x τ+E_y τ).

This is a quantitative address-separation requirement. It also says the *entire centered log vector* lies close to the boundary register when exit times are short, not just its exposed extrema. The signed hitting rows are computed exactly from (I+P_II)^(-1)(−P_IZ) (boundary unit rows included), where P is the transition probability matrix. No generic factorization, prime distribution, or independence claim is made.

## Exact capacity for shallow complement trees

Suppose every path exits within d steps and d<3δ/(4ε)=(3/4+o(1))log P. All signed exit rows must then be distinct, including those of boundary vertices. Pad each early-exiting path with dummy 3-way choices after stopping (do not alter its original sign). Thus every signed exit row equals 3^(−d) times an integer b-vector r, b=|Z|, with l1 norm ≤3^d and odd total coordinate sum. Each of the 3^d padded leaves contributed exactly one signed unit vector, so ||r||_1 is also odd. The exact ambient number of possible receipts is

    C(b,d) = Σ_(k odd, 1≤k≤3^d)
               Σ_(j=1)^min(b,k) binom(b,j) 2^j binom(k−1,j−1).

Conversely every such integer vector arises from an abstract padded signed leaf bank: choose signed leaves realizing its absolute entries, then fill the remaining even number with canceling pairs on one boundary label. The actual transition graph is more constrained, so C(b,d) is an upper capacity, not a claim of attainable prime realizations.

Hence a genuine factor core of v labels that admits such a shallow choice of transversals necessarily satisfies v≤C(b,d). If every starting vertex has all its possible exits at a single parity (the parity may vary with start), no mixed signed leaf is possible and the sharper bound is

    v ≤ 2 binom(3^d+b−1,b−1).

In particular a *single* boundary label with path-parity rigidity permits at most two vertices. With mixed parities the ambient capacity at b=1 is 3^d+1. This exact distinction mirrors Rule90 parity versus actual overlapping signed cells.

These are structural, computable rank-free tests. They do not yet force enough shallow first-hit routes from complete rough-site coverage, and no proof of Andrica follows solely from them.

## Archive roots and peers

- [Pythagorean named pair-space resistance](https://github.com/eliottcassidy2000/math/commit/107589a2be7573ac2f2051a24a0778dcab855ed0): the pair-distance inequality is an operator resolvent on named sites, rather than a scalar determinant.
- [affine Collatz height envelopes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-affine-odd-height-envelope-and-carry-debt.md): first-exit ascent is selected before comparing terminal heights.
- [Rule90 profinite Frobenius jet reads](https://github.com/eliottcassidy2000/math/blob/main/research/rule90_profinite_frobenius_clock_integral_twists_and_jet_reads_20261214.md): distinguish parity projection from full signed first-exit address.
- Fermat's center maximum principle and signed-cut transport motivate the chosen transition; this gives the full hitting-register representation and a finite leaf-capacity obstruction. The actual Gram third-moment improvement is orthogonal to the boundary reach test.
