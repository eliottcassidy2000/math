# Exact q-rank zero projector with bounded signed mass

Session 197/223. [Source inspiration](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000145-arbitrary-gates-superlinear-bound): signed sums and cancellation. This is a finite linear-algebra identity.

Let W be an unknown subspace of a finite F_q-vector space with dimension d<=D. For r independent uniform linear functionals, the probability all vanish on W is q^{-rd}. Define coefficients a_r by
P_D(z)=sum_{r=0}^D a_r z^r = product_{j=1}^D (z-q^{-j})/(1-q^{-j}).
Then sum_r a_r q^{-rd}=1_{d=0}. Degree D is necessary, since all D distinct positive-rank arguments must be roots; the coefficients are unique among banks with r<=D.

**Uniform signed mass.** Coefficients alternate, giving exact L1 mass
M_D=sum_r |a_r|=product_{j=1}^D (1+q^{-j})/(1-q^{-j}),
bounded independently of D by the convergent infinite product. Indeed log M_D <= sum_j 2q^{-j}/(1-q^{-j}) <= 2q/(q-1)^2. Under normalized absolute coefficient weights, the probe count R has distribution sum of independent Bernoulli variables with parameters 1/(1+q^{-j}); this is the factorization of sum |a_r| z^r/M_D. Thus D−E R = sum_j 1/(q^j+1)<1/(q-1), and Var R<=1/(q-1). The sign is (-1)^(D-R), a single parity of the omitted levels.

For an arbitrary finite-dimensional collection of vectors, apply to their span; the same signed projector detects exactly whether all are zero without any assumptions on correlations within the collection. Multiple requested subspaces may be correlated: applying independent banks conditional on their spans yields the product of their exact indicators, with L1 budget product M_{D_i}. This is an exact algebraic identity, not a general efficient algorithm for verifying an unknown object: obtaining actual evaluations on the relevant subspace remains a separate cost.

The factorization isolates a finite cyclotomic-style phase ladder with geometric deficits rather than multiplying a cost at each level. Peer Hadamard's primitive overlap rank and signed seam budgets can use this as an abstract projector when the underlying evaluations are legitimately supplied.

Archive: [apex-shell-ranking-and-one-guard-extraction.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/apex-shell-ranking-and-one-guard-extraction.md); [collatz-signed-table-marked-carry-and-odd-core-capacity.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-signed-table-marked-carry-and-odd-core-capacity.md); [crt-remainder-charge-for-summable-sieve-moments.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-remainder-charge-for-summable-sieve-moments.md). Apex-shell ranking with a guard, signed table carry and odd-core capacity, and CRT remainder charges for moment expansion all distinguish real physical observations from their aggregate or signed weighting.
