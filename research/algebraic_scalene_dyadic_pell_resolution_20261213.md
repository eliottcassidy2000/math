# Sharp dyadic resolution for the universal algebraic triangle

The [universal placement](https://github.com/eliottcassidy2000/math/commit/0cbe50b23a562d910793fa6e24f6ee90ced3c5e7) uses deficits √2/10 and √3/10. Inside one dyadic chart, or across masks with common total area S and common inner width j, separate ordered width atoms (2^i,2^h) with i,h∈[0,T]. The sharp order of the least nonzero atom gap is 1/T, with no Baker bound needed.

The gap is |a√2+b√3|/10, where a,b are signed exponent differences bounded by T. Multiplying by the single conjugate with one sign reversed gives |2a²−3b²|, a nonzero integer for a distinct pair. The conjugate has modulus at most (√2+√3)T. Hence
[
|X-X'|\ge [10(\sqrt 2+\sqrt 3)T]^{-1}.
]
Thus absolute atom error strictly below half that threshold suffices to identify and distinguish apparent dyadic labels once the common additive normalization is known. The claim is about resolution of supplied atom locations, not the cost of obtaining them from noisy curve samples or small atom masses.

The order is sharp by a literal Pell orbit:
[
2 a_ell+b_ell\sqrt6=(2+\sqrt6)(5+2\sqrt6)^\ell .
]
The rational part remains even; a and b are positive integers and satisfy 2a²−3b²=−1. Choose ordered blocks (2^a,1) and (1,2^b). They occur together in a single mask with inner width one and total area 2^a+2^b, so common area and inner-width normalization are automatic. Their atom gap is exactly [10(√2 a+√3 b)]^(−1). The successive max(a,b) have bounded ratios, so the upper O(1/T) witness extends to all sufficiently large chart depths by taking the last orbit point below T, not just a sparse subsequence.

In terms of width rather than exponent depth, the uniform resolution in these dyadic charts is proportional to 1/log(max width). This is a quantitative distinction between an exact rational ghost and a near-collision for the fixed algebraic geometry. It does not assert comparable conditioning on unrestricted integral widths.
