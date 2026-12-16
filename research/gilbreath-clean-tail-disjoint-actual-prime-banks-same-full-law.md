# Distinct actual prime banks can have the same complete clean-tail law

[Hadamard's inverse hazard polynomial](https://github.com/eliottcassidy2000/math/blob/a3c3824d6f7d948f5a84c411db36e3f143a47ab7/research/gilbreath-clean-tail-inverse-hazard-polynomial.md) identifies the real-rate directions missed by an m-site count once a bank has more than m factors. Real perturbations do not preserve prime moduli. Here is an unconditional arithmetic substitute: **for each fixed m there are disjoint banks of actual distinct primes, of the same large size, that agree on the entire marked survivor law for every initial set of at most m sites.** They even agree on the total number of endpoint-compatible extension classes, before normalization.

More precisely fix a positive integer L and a nonnegative integer m. For all sufficiently large X there are disjoint subsets A and B of the rational primes in (X/2,X], of the same cardinality (gg_{L,m} X/\log X), satisfying
```
         ∏_(p∈A) (p−L−j) = ∏_(p∈B) (p−L−j)       for all j=0,1,…,m.
```
These are literal prime-supported shifted-product identities, not synthetic eligible counts, repeated primes, or unproven prime-pair prescriptions.

## Abundant simultaneous smooth shifts

Fix a small constant (0<\eta<1/4), to be chosen in terms of m. Keep primes p in (X/2,X] for which every p−L−j, 0≤j≤m, has no prime divisor greater than ηX. A rejected p has a representation p=kq+L+j with q prime and k a positive integer at most 1/η. For each fixed k,j, the two forms q and kq+L+j have two different roots of their product modulo every prime outside the fixed divisor set of k(L+j). The classical two-linear-form [Selberg upper-bound sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) therefore bounds such q by (O_{k,L,j}(X/\log^2 X)). If a local prime prohibits the pair, only finite prime-value exceptions remain, which also satisfy the bound. There are only finitely many k,j; consequently almost all primes in the interval are retained. Write N for the number retained, so (N\sim X/(2\log X)).

## Count signatures, then cancel the overlap

For a subset U of the retained primes record the integer valuation vector of each product (prod_{p\in U}(p-L-j)), one vector for each j. All its entries are at primes q≤ηX. At one coordinate (j,q) the sum of valuations is at most (sum_{n\le X}v_q(n)\le X/(q-1)), since the shifted values for fixed j are distinct positive integers. The logarithm of the number of possible joint signatures is at most
```
      (m+1) Σ_(q≤ηX prime) log(1+X/(q−1)).
```
The contribution of q≤√X is O_m(√X log X). Above √X use dyadic intervals (ηX/2^{k+1},ηX/2^k] and the elementary upper bound π(t)≪t/log t. Summation bounds the log count by O(m+1)·η[1+log(1/η)]X/log X + o(X/log X). Choosing η sufficiently small makes this at most ((\log 2)N/4) for large X.

Now take only the (inom{N}{\lfloor N/2\rfloor}) middle-sized subsets. Some signature fiber has size at least (2^{3N/4}/(N+1)). A Hamming ball of radius N/10 has at most (exp(H(1/10)N)) elements, with binary entropy (H(1/10)<(3/4)\log 2) in natural units. So two subsets U,V in that fiber have symmetric difference exceeding N/10. Set (A=U\setminus V) and (B=V\setminus U). They are disjoint, equally large (at least N/20), and cancellation of the common primes preserves all product equalities. The proof is ordinary prime distribution and finite signature counting; it does not invoke a conjecture about simultaneous primes.

## Exact marked meaning

Take a fixed L-endpoint chart and fixed interior addresses. Once X is large enough, every prime under consideration is collision-free: all endpoint and interior addresses are distinct modulo each p. For j specified live sites, the number of endpoint-compatible choices at p that leave all j sites alive is exactly p−L−j. Thus the identities give equal raw CRT counts for every such event. The equality at j=0 supplies the same total number of classes. Inclusion–exclusion then recovers the entire labeled survivor law for any initial set of at most m sites; in particular all near-clearance statistics agree. The two banks are physically disjoint despite this identity.

This is a high-cardinality obstruction. It does not supply an equal-law collision for a bank bounded in length, a concrete low-cap collision, or actual prime-endpoint progressions. [The two-prime equal-mean search](https://github.com/eliottcassidy2000/math/blob/fa0af6598fe5e1c001ce958cbfb416d84e5af019/research/gilbreath-clean-tail-equal-mean-prime-pairs-through-ten-thousand.md) asks the complementary low-cardinality question; [the matched-moment gate](https://github.com/eliottcassidy2000/math/blob/300a790270ca81107303f13c74913fcfb7ef7b03/research/gilbreath-collision-free-matched-moment-clearance-gates.md) asks when the next unobserved moment changes the answer.
