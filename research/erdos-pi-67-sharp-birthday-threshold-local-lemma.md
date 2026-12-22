# Sharp lacunary birthday threshold for the adjacent-digit Cantor set

Status: proved (existence via the asymmetric Lovász local lemma); no claim of priority or of a solution for pi.

For an irrational real x define
```
D_N(x)=min_{0<=u<v<=N} ||(10^v-10^u)x||,
beta(x)=limsup_{N->infty} -log D_N(x)/log N.
```
The previous [birthday criterion](https://github.com/eliottcassidy2000/math/commit/5e3c777d96c14f85b3dfaa7fc41a80605f03098b) shows beta >= log_2(10) for any eventual adjacent two-digit decimal tail, while typical independent binary tails have beta=2 log_2(10). Here the universal bound is attained by a single irrational pure 6/7 tail. Thus even the optimal deterministic exponent cannot be raised using alphabet restriction alone.

## Multiscale construction

Index independent fair bits b_i by i>=0. For sufficiently large n set
```
f(n)=n/sqrt(log_2(n+2)), g(n)=f(n)/2,
M_n=floor(2^(n-f(n))), a_n=2^(-n+g(n)).
```
We forbid E(n,u,v), equality of the n-bit words starting at u and v, for 0<=u<v<=M_n and every n>=n0. The probability of each event is exactly 2^(-n), including overlapping words: the equality edges connect i to i+(v-u) for n values of i and form a forest of period chains, with n independent constraints.

Use the coordinate-intersection dependency graph. Each length-n event uses at most 2n bits. There are at most (M_m+1)^2 events of length m in total, and at most 4nm(M_m+1) whose coordinates intersect a given length-n event (choose a used coordinate, a location in one of two m-words, and the other starting position). Weight every event of length m by a_m.

Let T=floor(log_2(n)/2). The total activity of neighbors of length m<=T is bounded by
```
sum_{m<=T} 4*2^(m-3f(m)/2) <= O(2^T)=O(sqrt(n)).
```
For m>T the bound is
```
sum_{m>T} 8*n*m*2^(-f(m)/2)
= o(n/sqrt(log_2 n)).
```
Indeed f(m)>=sqrt(m) for all sufficiently large m; grouping by floor(sqrt(m)) bounds the tail by a fixed polynomial in sqrt(T) times 2^(-sqrt(T)/2), faster than any inverse power of T. The small-m contribution is also o(g(n)). All constants are absolute and the estimates are uniform in u,v and finite truncations of the dependency graph.

Choose n0 large enough that a_n<=1/2 and 2 times the sum of neighbor activities is at most g(n)*ln 2 for every n>=n0. Using log(1-a)>=-2a on [0,1/2], we obtain
```
a_n * product_{F neighbor of E}(1-a_length(F)) >= 2^(-n)=Pr(E).
```
The finite asymmetric local lemma gives positive probability of avoiding every event in any finite subfamily. Compactness of the binary product space gives one infinite word avoiding every event. In particular every sufficiently long length-n window has distinct contents at starts 0 through M_n. This is a prefix-extension statement; it does NOT claim that every translated window of the same size is repeat-free.

## Exact exponent

Take x=2/3+sum_{i>=0} b_i 10^(-i-1). This is a pure 6/7 decimal. The word cannot be eventually periodic because any fixed pair of positions in its periodic tail would repeat for arbitrarily large n, eventually inside the forbidden prefix. Hence x is irrational.

Given N large choose n with M_n>=N and n=(1+o(1))log_2 N (e.g. take n=ceil(log_2 N+3 log_2 N/sqrt(log_2(log_2 N+2))) for sufficiently large N). Every two of the first N+1 shifted fractions differ by a digit at some j<=n. Their real difference is at least (8/9)10^(-j), because the absolute later digit differences sum to at most 10^(-j)/9. Their distance modulo 1 equals their real distance, which is at most 1/9. Thus D_N(x)>=(8/9)10^(-n), giving beta(x)<=log_2(10).

Conversely for any pure two-digit tail, N+1 shifts and 2^n possible words force one identical length-n pair when N=2^n. The difference is at most 10^(-n)/9. This proves the lower bound and equality for the constructed x. The same argument applies to any adjacent pair by translation. Finite prefixes do not change the lower bound.

## Research bridges and pressure points

- [Rule 30 de Bruijn reset and dyadic prefix saturation](https://github.com/eliottcassidy2000/math/commit/27fd225e25a48250a809991756669acec9cc3e76) identifies a spatial quotient that forgets temporal bits after a reset. In the present collision problem it is essential to retain the named starts and shared coordinates, rather than count all word types or forget overlapping constraints.
- [July Moser–de Bruijn residue and parity atlas](https://github.com/eliottcassidy2000/math/commit/507293870dcfbbda6a9f328761d45cb81741ac07) brings restricted-digit series and binary address sparsity into the metagraph parity ledger. Here the exact exponent is the reciprocal of the base-ten binary digit dimension, not the random birthday exponent.
- [March Cayley–Delannoy pattern-avoidance and constrained coding](https://github.com/eliottcassidy2000/math/commit/2cf09795f51c96710c76261e27400238a1c6b97b) uses transfer matrices for finite-memory restrictions. The present forbidden family has growing memory; the intersection dependency graph and summable multiscale activities replace a fixed finite-state transfer matrix.
- [Shannon's multiplier sparsity exponent](https://github.com/eliottcassidy2000/math/commit/31a9d5fad8bab5ee8847eb655a3ff5031cd8e499) has the reciprocal exponent log_10(2) via a ninefold sumset; the mechanisms are different but both reach the full binary cylinder capacity. The sparse multiplier witness and the repeat-free witness need not be the same number. Nemenyi's all-lag energy and the sharp forbidden-denominator seam work offer independent pi-specific avenues.

This settles the extremal combinatorial separation threshold, but provides no upper bound for beta(pi). A proof that beta(pi)<log_2(10), or an arithmetic restriction ruling out the multiscale near-optimal words for pi, would exclude an eventual 6/7 tail. The supplied E-value and e-digit manuscripts do not themselves give such an estimate for pi. The local-lemma construction is an application of a standard theorem, not a claim that the underlying repeat-avoidance method is new.
