# Only power-of-two Pascal rows determine the last carry address

**Exact for any finite set of named starts A**, contiguous or not. At remaining depth u, the physical carry addresses are A+[0,u] and an address x has surcharge
```
m_A(u,x)=min { v₂ binomial(u,x−a) : a∈A, 0≤x−a≤u }.
```
This is the [shared formal correction bank](https://github.com/eliottcassidy2000/math/blob/67f0cd6a4458e6e1bed5a1952b52b14e414992e9/research/gilbreath_shared_carry_all_borrows_exact_saturation_and_block_decoder_20261215.md). A site needs max(0,s−1−m_A) correction bits mod 2^s. This proof extracts the last address layer without needing the full histogram or assuming a regular stride.

## Exact finite test

For positive depth N≥2, let D(A,N) be the largest surcharge over all physical sites in all rows u<N. Then
```
D(A,N) = max over 2^j<N of the largest surcharge in row u=2^j.
```
Equivalently, the least d≥0 such that, for **every** M=2^j<N, the following finite set equality holds is D(A,N):
```
A+[0,M] = A+{0,h,2h,…,M},     h=2^max(0,j−d).
```
This compares ordinary interval coverage with coverage by short progression translates in each named residue class of h. It is an exact stop test for arbitrarily irregular A: all addresses are present mod 2^(D+2). For N=1 the sole row already has surcharge zero.

**Proof.** For a nonpower row write u=M+b with M its highest bit and 0<b<M. For v in [0,b] or [M,M+b], Kummer subtraction gives exactly the small-row surcharge at v or v−M, respectively. If x is reached by one such offset, it already has a witness whose surcharge is no worse than the corresponding maximum in row b; the entire eligible small-row family embeds at x or x−M. Otherwise every eligible offset lives strictly in the middle gap b<v<M. The eligible offsets in row M at the same x then form exactly the same list: no outer offset from [0,b] or {M} is present. For any middle-gap v,
```
binomial(M+b,v) / binomial(M,v) = product_{i=1..b} (M+i)/(M−v+i).
```
The numerator has valuation v₂(b!) because 1≤i≤b<M; the denominator is a product of b consecutive positive integers, so its valuation is at least v₂(b!). Hence every middle witness costs no more in row u than in row M. The maximum in row u cannot exceed the worse of rows b and M. Induction proves the assertion. In row M=2^j the positive interior costs are j−v₂(v), with endpoints costing zero. Its offsets of cost at most d are exactly the displayed progression.

## Only the largest power is not enough

At depth 8 take A={0,1,2,3,5,7,8,10,13,14,15,16}. Row 4 already has all its addresses at cost zero, but row 2 at x=6 can only use v=1, of cost one. Thus the whole bank fills mod 8 rather than mod 4. These are actual physical names in the formal register, not a count of distinct parity types. Checked the power-row test on all 512 subsets of {0,…,9} containing zero at depths 2,4,8,16,32,64 (3,072 tests), plus this larger witness. The [single-parity arbitrary-start theorem](https://github.com/eliottcassidy2000/math/blob/ee836894b0782891987757c657e82000b0842e16/research/weil_gilbreath_dyadic_stride_all_precision_borrow_transfer_20261215.md) is recovered by the failed pair of offsets at min(A)+1 in the top power row. The contiguous saturation theorem instead samples an aligned power-of-two offset in every window.

This gives a decision test for when address growth stops, not a minimum-size placement at intermediate precision: [narrow strips may lose the address-count optimum](https://github.com/eliottcassidy2000/math/blob/3f5a2d48e40797df5a46269c712d52edc1b35f2b/research/gilbreath_narrow_scattered_address_layer_counterexample_20261215.md). Nor does the rule say anything about the distribution of signed corrections on primes or the unit wall.
