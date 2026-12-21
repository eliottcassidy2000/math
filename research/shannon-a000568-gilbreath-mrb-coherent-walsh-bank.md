# A000568 binary rails, Gilbreath Pascal rows, and actual MRB Galois phases

Combine the [odd/even low-digit tournament theorem](./shannon-a000568-divisor-dynkin-recursion-low-digits-level11.md), [even cycle-sector arrival bits](./euclid-a000568-every-even-cycle-sector-first-two-bits.md), [Gilbreath cap-three physical read](./shannon-gilbreath-cap-three-one-wrong-physical-read.md), and [coherent MRB prime phases](./shannon-mrb-coherent-galois-phase-vertical-support.md). This supplies a precise three-way dictionary. Its only conditional analytic result uses the stated consecutive-prime pattern conjecture.

Let T(n)=A000568(n), and let p_i range over consecutive odd primes, ignoring the finitely many small indices when a normalized formula requires it. At odd n≥5,
v₂(T(n))=(n−1)/2, and T(n)/2^((n−1)/2) ≡ 3 mod4 for n≡1 mod4 and 1 mod4 for n≡3 mod4.
Thus define b_i as the second least significant bit of the odd normalized value at n=p_i. It is 1 for p_i≡1 mod4, 0 for p_i≡3 mod4. Put χ_i=2b_i−1=χ_4(p_i).

A second, genuinely different tournament read is the first bit of T(2p_i)/2^p_i: it equals φ(2p_i)/2 mod2=(p_i−1)/2 mod2=1−b_i. More generally every even c-cycle-sector arrival bit at order n=2p_i+c−2 repeats that complementary read, by the sector theorem. These are named alternative views, not equality of the complete tournament numbers.

## The entire Gilbreath parity gate is a binary tournament Newton register

The first positive half-gaps are g_i=(p_(i+1)−p_i)/2. By the valuation formula,
g_i=v₂ T(p_(i+1))−v₂ T(p_i).
Consequently the entire absolute-difference triangle of half gaps can be obtained from trailing-zero counts of the successive prime-index tournament numbers, without their high digits. For parity, g_i mod2=b_i XOR b_(i+1), and |x−y| mod2=x XOR y. Hence the bit of the r-th absolute-difference row of those half gaps is
e_(r,i)=⊕_(j bit-subset of r+1) b_(i+j).
Equivalently its sign is
(−1)^e_(r,i)=∏_(j bit-subset of r+1) χ_(i+j)
since r+1≥1 has an even number of subset addresses. In a power-of-two row r+1=2^k, the gate is precisely the comparison of the two normalized tournament bits at prime indexes i and i+2^k. At depth r+1=2^k−1, all 2^k perspectives matter.

The even arrival rail gives the same gate, because replacing every b_i by its complement cancels in any positive difference. Mixing rails arbitrarily requires retaining the rail-selection word s: the gate changes by Δ^(r+1)s, exactly the missing XOR comparison. This is a literal simultaneous-parity/gluing rule. The prime subsequence is supplied externally; no claim that A000568 alone picks out primality.

## From each tournament/Gilbreath phase to an actual MRB automorphism

Given any finite Boolean linear functional of consecutive tournament bits, choose signs ε_(p_i)=(−1)^(linear functional of b_i,...,b_(i+L−1)), and θ_(p_i)=4π ε_(p_i), θ₂=0. As proved in the coherent phase note, these bounded integer marks define a genuine common-cyclotomic-frame automorphism of the union of the finite MRB normal closures. Kaczynski's convergence theorem then says the transformed finite MRB sum sequence converges exactly when
Σ_i ε_(p_i)/(p_i−1)
converges. The nonlinear remainder is uniformly absolutely convergent, so there is no extra analytic condition.

For the first-order prime color χ_i itself, convergence is unconditional: by the prime number theorem in progressions, the weighted sum Σ_p χ_4(p)/p converges, and replacing p by p−1 adds an absolutely summable series. Thus the raw second normalized tournament bit already produces a coherent convergent MRB phase.

For positive-difference Gilbreath rows this criterion reads genuinely joint prime colors. If the [Lemke Oliver–Soundararajan consecutive-prime pattern conjecture](https://arxiv.org/abs/1603.03720) is assumed for a fixed block length L and modulus four, each nontrivial Walsh character has weighted counting function O_L(x loglog x/log² x). Indeed the uniform leading terms of the 2^L patterns cancel, leaving the conjectured relative correction O_L(loglog x/log x). Partial summation therefore gives convergence of every corresponding prime reciprocal sum, because ∫_3^∞ loglog x/(x log² x) dx is finite. In particular all fixed Gilbreath-derived phase sequences would converge. This implication is conditional; the usual one-prime equidistribution does not prove it.

## Exact equivalence of a finite complete MRB phase bank and weighted block discrepancies

Fix L. For a∈F₂^L let
W_a(X)=Σ_(p_i≤X) 1[(b_i,...,b_(i+L−1))=a]/(p_i−1),
W(X)=Σ_a W_a(X).
For a mask u∈F₂^L the linear phase sum is the Walsh transform
S_u(X)=Σ_a (−1)^(u·a) W_a(X).
Consequently the following are equivalent, unconditionally as statements:
(i) all 2^L−1 nontrivial coherent MRB phase sequences in this marked prime tournament bank converge;
(ii) every centered weighted block discrepancy W_a(X)−2^−L W(X) has a finite limit.
Walsh inversion gives one direction, direct summation the other. This is stronger than just a loglog-weighted equidistribution statement. It isolates precisely what extra number-theoretic information the entire binary/Gilbreath bank asks the MRB carrier to preserve.

The local Newton change of coordinates on length L is an invertible Pascal matrix over F₂, so the equivalence is unchanged if the nontrivial Walsh tests are taken in the complete Gilbreath Newton sign-address register. Keeping only individual low rows is not enough for arbitrary higher correlations. This is an exact information equality between the three mathematical constructions, not an unconditional proof of the consecutive-prime pattern conjecture or of the original Gilbreath leading-wall statement.
