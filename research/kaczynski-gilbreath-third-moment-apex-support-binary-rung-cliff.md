# Third-moment Gilbreath apex support: the separated binary-rung jump

2026-12-22. Extends [Shannon's exact minimal apex support](https://github.com/eliottcassidy2000/math/commit/d26228131c247bea1d1b21e1a9f17b7ce115651d) by requiring the marked integer apex to annihilate a quadratic source-label trend. This is an all-N formal/integer-chart theorem; it does not assume the primes can attain every comparison chart.

## Theorem

For N>=3, let s_3(N) be the minimum support of a genuine formal Gilbreath apex coefficient polynomial of degree N on the oriented source row, subject to divisibility by (1-z)^3. Then
- If N is dyadic (N>=4), s_3(N)=4.
- If N=A+B has exactly two binary ones, A>B powers of two: s_3(N)=4 for A=2B, but **s_3(N)=6 for every A>=4B**.
- If popcount(N)>=3, s_3(N)=2^popcount(N).

In particular the N=5 and N=9 apertures have a six-source third-order cliff: their parity mask only needs four sources, and ordinary second-order cancellation reaches four, but quadratic trend cancellation needs six. N=6 is different: four suffice.

Additional exact families for higher order q: if popcount(N)>=q>=2, parity support 2^popcount(N) is attained with vanishing order at least q. For dyadic N and q=2^j<=N, s_q(N)=q+1; also for q=2^j−1>=3, q<N, s_q(N)=q+1.

## Lower bound

Every degree-N source polynomial P has endpoints c_0,c_N in {−1,1}, because each endpoint has only one backward predecessor. The coefficient parity mask is the N-th Pascal row. The orientation constraint and strictly realized sign charts are as in Shannon's theorem. A zero of order at least r gives r independent linear equations on the marked coefficients: sum_i c_i i^j=0 for 0<=j<r. By the Vandermonde determinant, a nonzero polynomial with such a root needs at least r+1 distinct support sites. Lucas gives the independent parity lower bound.

For N=A+B and A>=4B (write A=2^a,B=2^b), Lucas forces the four odd coefficients at 0,B,A,N.

Suppose support were exactly four. Test the quadratic Q(i)=(i-A)(i-B), which must sum to zero against P. Since Q(0)=Q(N)=AB and the two interior values vanish, the endpoint signs must be opposite. Normalize c_0=1 and c_N=−1. Constants and linear moments give c_A=−c_B and c_B=−(A+B)/(A-B). This is not an integer: (2^(a-b)+1)/(2^(a-b)-1) is integral only for the adjacent-rung case a-b=1. Thus four is impossible.

Suppose instead there is exactly one extra site C not among the four forced ones. It has a nonzero even coefficient c_C. The same quadratic test rules out opposite endpoint signs, because then c_C(C-A)(C-B)=0. Normalize both endpoints to +1. The quadratic test becomes

    c_C(C-A)(C-B) = -2AB.

In particular both nonzero distances |C-A|,|C-B| are powers of two (absolute integer factors of 2AB). If C lies outside [B,A], their difference A-B is a difference of powers of two. The 2-adic valuation identifies the smaller as B, and the larger as A; that forces C=0 or N, excluded. If B<C<A, their sum is A-B. But A-B=2^b(2^(a-b)-1) has a-b consecutive binary ones. For a-b>=3 it cannot be a sum of two powers of two. For a-b=2, the only options are C=2B or3B. In both cases c_C=4. The constant and linear equations then force c_A=−7/3 or −11/3, again impossible. Thus five is impossible for every separated pair. No assumption that the remaining coefficients have magnitude one or two was used.

## Attainment with actual formal charts

Use Shannon's dyadic sum/difference compiler: for any decomposition of N into r>=2 dyadic powers (repetitions allowed), the product ∏(1-z^m_i) is a legal source polynomial. Reserve two blocks as geometric sums and the final oriented two unit differences, as in that proof. All resulting charts have strictly positive-integer gap realizations, preserving any chosen finite source residue class after scale and translation of the gap vector.

- Dyadic N>=4: use N/2,N/4,N/4. With w=z^(N/4), the product (1-w²)(1-w)^2=1-2w+2w³-w⁴ has exactly four nonzero coefficients and order three.
- Adjacent A=2B: use B,B,B, giving (1-z^B)^3, support four.
- Separated A>=4B: use A/2,A/2,B. The six terms (1-z^(A/2))²(1-z^B) have distinct exponents because B<A/2. Their coefficients are 1,-1,-2,2,1,-1 in increasing support order.
- popcount(N)>=3: use all distinct dyadic summands; unique subset sums give exactly the Lucas support and order popcount(N).

The extra higher-order families follow just as directly. For dyadic N and q=2^j, use q equal blocks N/q: support q+1. For q=2^j−1, take q−1 blocks of size d=N/(q+1) and one block of size 2d. The product in w=z^d is (1-w)^q(1+w). Its degree is q+1 and the coefficients are alternating differences of consecutive binomial coefficients. Since q is odd there is exactly one zero, at the central index, giving q+1 nonzero sites. The Vandermonde lower bound proves optimality.

## Why the extra condition matters

On any fixed strictly realized comparison chart, the apex is linear in source coordinates. Order two already annihilates a linear source trend. Order three is exactly the condition that it also annihilates a quadratic source trend. In a strict fiber small perturbations of a quadratic trend do not cross a sign wall; the extra support is the precise price of that third vanishing moment. It is a comparison-frame theorem, not evidence that real prime sequences themselves have a globally quadratic background.

## Three archive transfers

- [Separated-slab Prouhet minimum](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/research/gilbreath-separated-slab-prouhet-minimum-support.md): a distinct ±1 stencil of order three costs six, whereas dyadic N here reaches four using coefficients ±2. The endpoint and Lucas constraints recover six exactly on the separated two-bit aperture. This distinction is why raw mark counts and integer amplitudes must not be conflated.
- [Sharp discrete GRH smoothing loss at all orders](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/research/grh_riemann_smoothing_sharp_discrete_prouhet_loss_20261212.md): zero low moments hide a block entirely from a completed smoothed observer. The present theorem prices the first additional annihilated trend in the literal Gilbreath source chart. It does not assume prime Euler-product coefficients are arbitrary signed blocks.
- [Erdos #600 Hall inverse conditioning on general rational rails](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/research/erdos600_hall_tensor_unit_root_multiplicity_general_rails_20261214.md): the exact multiplicity of a unit root controls worst inverse amplification, not simply the number of different roots. Our higher-order sparse apex witnesses likewise preserve the actual multiplicity and expose the cost of making one more smooth direction invisible.

This is a complete order-three support classification and a set of sharp higher-order families. It does not resolve the higher-order support problem at every N,q, the prime-adjacency sign-realization step, or Gilbreath's conjecture.