# Admissible marked port conflicts first appear at polynomial root height

Fix a positive odd squarefree center C. Suppose a fully marked trace-zero matrix T modulo N passes the [exact determinant-sign lift test](https://github.com/eliottcassidy2000/math/blob/1298f1db3a7921ad56229da196d4abb95c0efafd/research/square_sum_periodic_integer_palettes_local_global_center23_20261214.md#addendum-the-exact-fully-marked-sign-test-at-every-odd-squarefree-center), where N includes the indicated bad-prime precision and any extra dyadic digit needed for the root marks. For every ε>0 there is a genuine conflict between positive distinct roots both at most **O_(C,ε)(N^(6+ε))**, carrying the given marks. More generally, for M ≥ K_(C,ε) N^(6+ε), there are ≫_(C,ε) √M/N^(3+ε) disjoint such conflicts through M. This is a polynomial onset bound in the *growing period*, not a sharp count for fixed periods; the [fixed-period divisor-cluster matching](https://github.com/eliottcassidy2000/math/blob/f0786de4088bb9677e92443d8e98bf283d4bd2bd/research/square_sum_balanced_composite_gap_matching_and_edit_barrier_20261214.md) is stronger in its own range.

## A bounded catalogue of integral seeds

In the marked test the prime ℓ used to realize a permitted norm sign pattern can be chosen once and for all for that pattern, independently of N. There are finitely many sign patterns for fixed C. The seed is cyclic at every unramified prime anyway, even if that prime happens to equal ℓ: the seed has trace zero and its determinant is prime to the unramified prime, so its reduction cannot be scalar there. Matching the cyclic determinant classes still gives an SL₂ conjugator mod N by local norm correction. Thus seed entries are O_C(1).

## A small lift of a determinant-one matrix

Every g in SL₂(Z/N) admits an integral determinant-one lift G with entries N^(2+o(1)), uniformly in g. Choose the lower entry c of the first column as a representative in [1,N], and the upper entry a₀ in [0,N). Primes dividing both c and N do not divide a₀. For every other prime p|c, choosing a=a₀+Nt excludes only one residue of t mod p. Let k be the number of these primes. Inclusion–exclusion gives, over any interval of T integers, at least T∏(1−1/p)−2^k allowed integers. Choosing T>2·4^k suffices; since c≤N, this is N^o(1). Thus a,c are coprime with a=N^(1+o(1)).

Complete that column to determinant 1 by a Bézout second column of size O(|a|+|c|). Modulo N, any other second column making determinant 1 differs from it by a multiple of the first column, as is seen in this determinant-one basis. Add a multiple of size at most N, giving the desired lift and size bound. Conjugating a bounded seed by G gives an integral triple X of size N^(4+o(1)).

## Positivity costs only two additional powers of N

For a triple X=(a,b,z) of norm 2C, define s₁=3a+4b and s₂=4a+3b. If |z| is larger than a constant depending on C, then
```
min(s₁,s₂) ≤ (7/2)(a+b) ≤ (7/√2)√(z²+2C) ≤ (5−c₀)|z|
```
for an absolute c₀>0, since 7/√2<5. If z>0, take the future null vector V=(3,4,5) or (4,3,5) with the smaller sᵢ; its polar product B(X,V)≤−c₀|z|. If z<0, negate its first two coordinates only; then B(X,V)≥c₀|z|. In both cases the two leading root coordinates in the marked parabolic transform are positive and distinct. The leading coefficient is comparable in absolute value to ‖X‖, and the linear and constant coefficients are O(‖X‖), uniformly. The transform parameter can therefore be any sufficiently large multiple of 2N. It preserves the full matrix residue and has size O(‖X‖t²). If |z| is bounded in terms of C, then all of X lies in a fixed finite set. Do one preliminary transform along a fixed nonorthogonal null direction with t=O_C(N), making |z| large at cost O_C(N²), then apply the same choice of positive direction.

Taking t=O_C(N) yields size N^(6+o(1)). Alternatively take the allowed multiples in a short fixed-ratio terminal interval with upper endpoint of order √(M/‖X‖) after the preliminary transform if one was needed. For M≥K_(C,ε)N^(6+ε), there are ≫√M/N^(3+ε) such multiples. The positive root coordinates are strictly increasing there and have disjoint ranges (choose the interval ratio greater than 3/4), giving a matching. The statement is about root height; the corresponding port labels are quadratic in the roots.
