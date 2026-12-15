# The sharp endpoint tent keeps exponentially many near-ties without a wheel dilation

The [sharp endpoint tent](https://github.com/eliottcassidy2000/math/blob/2a96032ee185071839f497516adae6d9ae6cdc05/research/gilbreath_endpoint_piece_count_sharp_exponential_tent_20261215.md) has 2^h T integer near-ties at depth h. The [wheel-dilated construction](https://github.com/eliottcassidy2000/math/blob/1668c70f3598dea688778fe4996b16d5248ba230/research/gilbreath_endpoint_tent_exact_per_prime_singular_factor.md) makes every branch admissible by coarsening the endpoint lattice. Here keep the original integer **half-gap** lattice: for any fixed M≥2, even T=1 works, and at least a constant times 2^h T/log(h+2) near-ties are individually prime-tuple admissible. No scale growing with h is required.

## Exact local obstruction

The fixed gaps in the Newton construction collapse to b_i=M·2^(h−1−i)3^i for 0≤i<h, by the binomial theorem. Their cumulative sums are M(2^(h−k)3^k−2^h), 0≤k≤h. Put C=2^h M. For a moving first half-gap x, the raw prime offsets are therefore
```
{0} ∪ { 2(x−C+M·2^(h−k)3^k) : 0≤k≤h }.
```
The factor 2 makes the tuple admissible at 2. For an odd q dividing M, the fixed block collapses to one class and the anchor adds at most one more. At q=3 not dividing M, the two fixed-block classes before multiplying by 2 are x and x−C; the anchor fills the missing class exactly when x≡−C mod 3. For q≥5 not dividing M the fixed block is a translate and nonzero dilation of the first h+1 powers of 3/2. If the ratio is not primitive, even its entire subgroup has at most (q−1)/2 elements. If it is primitive but q>h+2, there are too few sites. In the remaining case the block fills the nonzero circle with one translated hole, and the anchor fills it exactly when x≡C mod q.

Thus the entire filter consists of one residue per prime in
```
B_(h,M) = {3 if 3 does not divide M}
          ∪ { primes q∈[5,h+2] : q∤M and ord_q(3/2)=q−1 }.
```
This is the 3/2 analogue of the [older mod-2-geometric staircase](https://github.com/eliottcassidy2000/math/blob/64fd21e058c7b52d698766d799e75bb9198f1b09/research/ramanujan_gilbreath_append_staircase_artin_and_common_wheel_price_20261213.md), but here the endpoint remains on the original lattice and we keep all near-zero bands.

## Count on the unchanged lattice

For integer 1≤T<M the strict near-tie addresses are x=(2j+1)M+e with 0≤j<N=2^(h−1) and 0<|e|≤T. For each fixed e, every q∈B_(h,M) forbids exactly one j class, because 2M is a unit there. For any subset of primes its intersection is one CRT class, with count N/product(q)+O(1). Truncate inclusion-exclusion at consecutive odd and even orders of size 20(log log(h+3)+1). The sum of the reciprocal probabilities is at most log log(h+3)+O(1), so the first omitted elementary symmetric sum is O((log(h+2))^(-2)), by the factorial bound. The aggregate CRT errors are at most exp(O(log(h+2) log log(h+3)))=o(N/(log(h+2))²). Thus, uniformly in M and e, the number is
```
N product_(q∈B_(h,M))(1−1/q) + O(N/(log(h+2))²).
```
The product is bounded below by the full Mertens product through h+2, of order 1/log(h+2). Summing over the 2T choices of e proves the claimed exponential count, with absolute constants for large h. This argument needs no distribution theorem about primes for which 3/2 is primitive.

For h=14, M=2, T=1 the active odd primes are 3,7,11 and the two endpoint progressions contain 4,255 and 4,256 admissible near-ties. An exhaustive replay across h=1,…,14, M∈{2,3,5,7}, e=±1 verified 131,064 endpoint classifications by checking the actual offset residues, not the tent formula alone.

This is a **prime-tuple admissibility** result. It rules out using admissibility alone to get a polynomial near-tie bound at the original grid. For each fixed admissible pattern, the usual Hardy–Littlewood asymptotic would produce infinitely many prime copies, and requiring them consecutive changes only a lower-order term by the upper sieve on each of the finitely many omitted sites. This conditional observation supplies neither a common translating prime for all endpoints nor an unconditional statement at growing depth, and it does not target the wall starting at 2.
