# Exact Newton charge for a boundary spike in the Gilbreath binary lane

Use [Littlewood's exact two-step lane rule](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md) and [Euclid's sharp Markov benchmark](https://github.com/eliottcassidy2000/math/blob/0cf143066351e991362d470b1dc85f7eb815507e/research/euclid-gilbreath-markov-binary-lane-sharp-exponent.md). All results below are for a certified binary lane; none assumes that prime half-gaps follow a Markov law.

## An exact constructive cap

Fix any backward gate word g_0,…,g_(T−1), and put b_j=(Δ^j g)_0 over F₂. Impose the restriction that the initial height lane is binary except possibly for its left endpoint. The least possible initial cap with a nonbinary depth-T left apex is exactly
    M = 2 + Σ_(j<T) b_j.

The right-hand binary tail stays binary and evolves by XOR independently of the gates. Write its time-j left bit as a_j. As long as the exceptional endpoint has height h≥2, its local update with neighbor a_j subtracts a_j under an open gate (b_j=0); under a charged gate (b_j=1) it subtracts 2−a_j. Thus survival costs at least one per charge. If the exceptional height ever drops below two the whole lane is binary and remains so. Conversely, prescribe a_j=b_j for every j, and recover the initial binary tail via the triangular Pascal transform: the coefficient of the newest input bit at row j is one. Start the exceptional endpoint at the displayed M. Its height then subtracts exactly b_j and finishes at two. This realizes a boundary path, not every arbitrary optimal predecessor path.

Independently replayed all 16,382 gate words of lengths 1 through 13, using the Pascal inverse to build the height word and the absolute-value two-step local rule to advance it.

## A new sharp higher-memory example

For a period P that is a power of two, Δ^P=I+shift^P kills the periodic gate lane. Each phase therefore has a finite exact boundary cost obtained from its first P Newton bits. In particular period-four 0011 has initial Newton bits 0,0,1,0 (then zero forever). Cap three realizes this entire tape: start the height lane at 3 followed by the binary periodic word 0011 itself, since its left Newton bits match the gates.

In an order-r finite-memory gate model, put one vertex per r-bit context and weight the state edges by their transition probabilities. Let ρ be the largest geometric mean of a positive cycle accessible from the stationary support. Path loop-erasure leaves a bounded simple path and gives each word probability O(ρ^T), with the constant depending only on the finite model. Euclid's sparse path count is polynomial at fixed cap, so the survival limsup to power 1/T is at most ρ. If some maximizing cycle spells a dyadic word with an admitted phase whose Newton cost is at most M−2, the boundary construction supplies matching lower probability for every sufficiently long horizon. The exponent then exists and equals ρ, even when the initial height must be deterministic.

For example, under a binary order-two model, give the next-bit transitions along 00→01→11→10→00 probability 9/10 at every context and the other transition probability 1/10. The model is stationary with uniform context distribution, since the preferred and alternate edges are each permutations. The sharp cap-three exponent is 9/10, while both constant tapes and the alternating tape have exponent 1/10. Thus the three witnesses that suffice for memory one need not suffice at memory two.

The raw spectral bound need not be attained: for the deterministic 001 cycle with its stationary three-phase mixture, ρ=1 but no bounded initial heights survive arbitrarily long by the [periodic non-dyadic cooling theorem](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-binary-gate-periodic-and-fair-cooling.md). A general classification of maximizing higher-memory cycles at a given cap is open here.
