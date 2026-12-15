# All-hot consecutive-prime triangles in every sufficiently late short interval

Fix m≥2 and 0<ε<5/12. There is a constant c=c(m,ε)>0 such that, for every sufficiently large X and positive integers Q,H satisfying
```
Q+H ≤ c log log X / log log log X,
```
the interval [X,X+X^(7/12+ε)] contains m **consecutive actual primes** with the following properties:

- Their entire span is O_m(Q+H).
- Below the prime row, halve every cell of their difference triangle. Every such integer is divisible by Q and greater than H, and every two different cells differ by more than H.
- The primes themselves may all be required to be 1 modulo 2Q.

This combines the [all-hot translated packets](https://github.com/eliottcassidy2000/math/blob/3e32352f42dbc4658a0f860a37405933c5a0bba8/research/gilbreath_consecutive_prime_all_hot_injective_triangles_erdos_20261214.md) with the [short-interval and uniform-modulus construction](https://github.com/eliottcassidy2000/math/blob/3e32352f42dbc4658a0f860a37405933c5a0bba8/research/gilbreath_fixed_modulus_uniform_run_bound_via_short_prime_strings.md). In particular this is **uniform both in the starting interval and in two growing height/modulus parameters**, not just the existence of infinitely many translates of one fixed configuration.

## Prescribe a lacunary bank at the needed scale

Set θ=7/12+ε, θ'=7/12+ε/2. Fix k large enough in terms of m for [Maynard's short-interval Theorem 3.4](https://ora.ox.ac.uk/objects/uuid%3Aa08a24aa-e17c-4323-8aea-a1782d68c694/files/m19d2e3b9605819f668974f67909377e6#page=4). Let L be the least positive multiple of 2Q times k! that exceeds 2H. Thus L=O_m(Q+H), rather than O_m(QH). Write R=2^m+2 and use the offsets b_j=1+L R^j, 1≤j≤k. Modulo a prime p≤k all offsets agree; for a prime p>k the k offsets cannot exhaust the residue classes. The bank is admissible.

For every non-bank offset t between its endpoints, choose a distinct prime s_t exceeding b_k and coprime to 2Q. Writing S=Q+H, there are O_m(S) such t, so all these primes can be taken from [C_m S²,2C_m S²], enlarging the fixed constant also for small S. This is a direct consequence of the prime number theorem. Use the CRT, as in [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/pdf/1311.7003#page=3), to choose
```
G = 2Q product_t s_t,
u ≡ 0 (mod 2Q),    u ≡ -t (mod s_t),    0 ≤ u < G.
```
The forms Gn+u+b_j remain admissible: at any p dividing 2Q their constant residues are 1; at s_t their constant residues are b_j−t, nonzero; elsewhere the coefficient is invertible and admissibility follows from the original shifts. Every non-bank entry Gn+u+t in the interval is composite for sufficiently large X.

The CRT modulus has log G=O_m(S log(2S)). The allowed S makes G at most a sufficiently small fixed power of log X, by choosing c small depending on m,ε. Apply Maynard's theorem to integer n for which [Gn+u+b_1,Gn+u+b_k] stays within [X,X+X^θ]. Its left endpoint is asymptotic to X/G, and its length is asymptotic to X^θ/G, which exceeds (X/G)^θ' for all large X. Both coefficient hypotheses hold uniformly: G fits the prescribed power of log(X/G), and u+b_j is O(G+S)≪X/G. Hence at least m bank sites are prime for one such n. All other positions are composite, so the first m prime sites within the bank interval are consecutive in the actual prime sequence. The theorem is not used to predict a particular subset of the bank.

## All the chosen subsets work

For the selected indices j_1<⋯<j_m, the r-th signed difference of the primes equals L times a polynomial in R. Its largest term has coefficient +1. All coefficients have magnitude at most 2^(m−1), and a difference between two such cells has coefficients of magnitude at most 2^m. With R=2^m+2, the sum of all smaller powers with these coefficient bounds is strictly smaller than one copy of the leading power. Consequently every signed difference is positive and the absolute-difference triangle is exactly the signed one; two cells with different starts or orders have distinct coefficient vectors and cannot coincide. All values and all nonzero pair differences after halving are multiples of L/2, which is a multiple of Q and exceeds H. The diameter b_k−b_1=O_m(S) proves the span bound.

## Consequence for local run rules

Choose m=d+w+1. In every interval of the stated size there is then a run of w consecutive depth-d half-gap values, all **positive, pairwise separated, above H, and divisible by Q**, in an O_m(Q+H)-span packet. Taking Q even also gives a normalized parity run, and putting any fixed collection of odd divisors into Q gives simultaneous divisibility. The construction is in a bounded-to-polyloglog local gap window, not under a claim of a global Cramér bound. It neither controls depths growing with X (m is fixed) nor touches the prime-2 anchored wall.

## Pre-sieving the holes improves the joint parameter range

The restriction above can be enlarged to
```
Q+H ≤ c log log X / log log log log X.
```
All other conclusions, including the span O_m(Q+H), stay unchanged. The saving is in the CRT construction: do not assign a separate large prime to positions already covered by ordinary small divisors.

Write S=Q+H, B=product_j b_j, and z=floor(S^(1/8)), with bounded S treated by the original construction. For every p≤z not dividing B, first impose u≡0 mod p. These choices are compatible with u≡0 mod 2Q. This never excludes a bank form, and it immediately eliminates every non-bank t with such a small divisor. The remaining positions in an interval of length O_m(S) number
```
O_m(S log log(3S) / log(3S)).
```

Here is an elementary Selberg upper bound for that count. Let D be the squarefree d≤z coprime to B (so every prime factor is among the chosen primes), and set G0=sum_(d in D) 1/φ(d). Use a divisor-weight majorant (sum_(d|t) λ_d)^2 where λ is supported on D and λ_1=1. Its total is bounded by length/G0 + O(z^4). For completeness put y_r=μ(r)/(φ(r)G0) on D and choose λ_d/d=sum_(r∈D,d|r) μ(r/d)y_r. Möbius inversion gives sum_(d∈D,r|d) λ_d/d=y_r and λ_1=1. The identity gcd(d,e)=sum_(r|d,e)φ(r) diagonalizes the main quadratic sum sum_(d,e)λ_d λ_e/[d,e] into sum_r φ(r)y_r²=1/G0. Also |λ_d|≤d/φ(d)≤d: after extracting d, the remaining squarefree sum of reciprocal φ is bounded by G0. The counting remainder is at most (sum |λ_d|)²=O(z^4).

The unrestricted sum of μ²(d)/φ(d) through z is ≫log z, since squarefree integers have positive density and φ(d)≤d. Splitting a squarefree d into its B-part and its part coprime to B bounds that unrestricted sum from above by G0 times B/φ(B). The standard Mertens bound gives B/φ(B)≪log log(3B)=O_m(log log(3S)), since B is a product of a fixed number of O_m(S) offsets. One way to see that bound is to split the Euler product for B/φ(B) at log B; the larger primes contribute a bounded factor because B has at most log B / log log B of them. Substituting z proves the count, since z^4≤S^(1/2).

Only now assign separate primes of size O_m(S²) to the surviving non-bank positions. The small primes cost O(z log z) in the log of the CRT modulus; the larger primes cost O_m(S log log(3S)). Include 2Q by least common multiple. Exactly the same admissibility check and Maynard interval comparison now apply as soon as S log log(3S) is a sufficiently small multiple of log log X. The displayed enlarged range ensures that, because for S near its upper limit log log(3S) is of order log log log log X. This refines the parameter range, not the 7/12+ε exponent or the fixed depth requirement.

## Averaging the small-prime choices removes the remaining logarithmic loss

In fact **Q+H≤c log log X** suffices, with the same m,ε, interval, span and conclusions. Write S=Q+H, M=2Q, and take z=floor(S^(1/8)). Continue to impose u≡0 mod M. At each prime p≤z not dividing M, choose independently and uniformly one residue t_p that is not occupied by any bank offset b_j; impose u≡−t_p mod p. Admissibility makes this possible. This only randomizes the search for a deterministic CRT choice.

For an undesired offset t that survives the forced conditions at primes dividing M, we must have (t,M)=1. At a free small prime where t is not in any bank class, its probability of surviving is at most 1−1/p; at a small prime where t agrees with some b_j, survival is certain. Therefore the survival probability is at most
```
[product_(p≤z, p∤M) (1−1/p)] product_(j=1)^k f_M(|t−b_j|),
f_M(n) = product_(p|n, p∤M) (1−1/p)^(-1).
```
The prefactor is O(M/[φ(M) log S]) by Mertens. The mean of the product of the shifted factors, summed over admissible t, is O_m(S φ(M)/M). In detail, for each individual j raise f_M to the fixed power k and expand
```
f_M(n)^k = sum_(d|n, (d,M)=1) v_d,
v squarefree multiplicative,  v_p=(1−1/p)^(-k)−1=O_k(1/p).
```
For each d≤O_m(S) coprime to M, CRT and inclusion-exclusion count t≡b_j mod d with (t,M)=1 in our interval as length·φ(M)/(d M)+O(2^ω(M)). Removing bank positions only decreases this count. The main weighted sum is bounded by the convergent product product_p(1+v_p/p). The error is at most 2^ω(M) product_(p≤O_m(S))(1+v_p)=S^o(1), because M≤2S and the product is a fixed power of log S. This is negligible against S φ(M)/M. Hölder over the k shifted factors proves the claimed product-sum bound. In particular the factor φ(M)/M cancels the omission of the forced primes in the survival product.

Thus some deterministic choice of the small residues leaves only O_m(S/log S) unwanted offsets. Give those survivors distinct new primes of size O_m(S²) as before. These large primes cost O_m(S) in log G; the small primes and M add O(z log z + log M). So log G=O_m(S). Choosing c small now allows S up to c log log X while satisfying Maynard's interval and coefficient hypotheses. The same lacunary offsets, including their O_m(S) span, are retained. No probabilistic assumption about primes is used: only the finite pre-sieve is averaged.

## Consequence: the uniform small-modulus run screen reaches Q of order log log X

The entire proof works with any prescribed reduced a modulo 2Q by replacing 1 in every b_j with its representative in [1,2Q]. All size bounds remain uniform in a. The proof of the pre-sieve still forces u≡0 mod 2Q; hence the surviving nuisance offsets must remain coprime to 2Q, independently of the representative a.

Fix d and ε. Use m=d+2 and apply the theorem in both classes 1 and −1 modulo 2Q, now uniformly for 2≤Q≤c_(d,ε) log log P. Then any constant-residue run modulo Q on the depth-d half-gap row with leftmost supporting prime P has length O_(d,ε)(P^(7/12+ε)/log P), improving the modulus range of the [earlier location-dependent screen](https://github.com/eliottcassidy2000/math/blob/3e32352f42dbc4658a0f860a37405933c5a0bba8/research/gilbreath_fixed_modulus_uniform_run_bound_via_short_prime_strings.md). In brief, if the supporting prime hull covered the entire short interval, each class would supply a depth-d cell congruent to zero, ruling out a nonzero constant. An all-zero depth-d run forces its supporting previous row to be constant modulo Q; a cell from either monochromatic block forces that constant to be zero. Repeat up to the half-gap row. All supporting primes would then agree modulo 2Q, contradicting the two distinct classes inside the interval. For d=0 the contradiction follows directly from the supporting half-gaps. The remaining short hull has O(P^(7/12+ε)/log P) primes by [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708).

This is still far larger than a logarithmic run bound. It is uniform over start and small modulus at a fixed depth, not a Cramér-scale upper bound.
