# Prime-field trace windows realize the hard shared clocks

**Status: PROVED**, unconditional, for one common multiplier supplied as part of the instance. The fixed multiplier 3/4 is not covered. This realizes the [width-two clock gadget](riemann_two_reciprocal_clock_windows_sharp_20261210.md) in true finite-field trace observations, not just supplied exponent residues.

**Decision problem.** The input consists of distinct odd primes q_i, one integer a coprime to their product, and sets W_i of at most two residues mod q_i. Is there an integer t with a^t+a^(-t) in W_i modulo q_i for every i?

**Theorem.** This problem is NP-complete. The hard instances can use only odd local orders, with actual field primes polynomially bounded in the originating 3-SAT input size. Their effective period-overlap graph may be bipartite of maximum degree three. No discrete logarithms, order oracles, or unproved prime distribution estimates are needed in the reduction.

## 1. Keep the clock periods numerically small

Use the two-window clause cycle and orientation-breaking copy paths. Instead of a hub with unbounded degree, distribute each variable bit along a binary tree of copy paths and place one original occurrence endpoint at each leaf. Use fresh internal vertices throughout. Each copy path is blocked for signs under either truth choice, so no sign path joins two base vertices through a wire. Option equality still propagates through the entire tree. The clause proof is unchanged. The underlying graph has degree at most three: each clause vertex has two cycle edges and one wire, tree nodes have at most three tree adjacencies, and internal wire nodes have two. Choose path lengths two or three to make the underlying graph bipartite, with the six-cycle vertices alternately colored.

Choose a distinct odd prime P_e for every overlap edge and also a private odd prime for each vertex to distinguish its four local states. All these primes can be chosen polynomially bounded. For example, pick by trial division a prime R in (m+5,2m+10) using Bertrand's postulate, where m is at least the number of edge and private factors plus the number of vertices. Assign distinct nonzero residues mod R to the factors and find one odd prime in each of those classes (impose oddness via CRT mod 2). [Linnik's least-prime theorem, as stated and refined by Xylouris](https://arxiv.org/abs/0906.2749), bounds the search by a fixed power of 2R. Trial division and sequential search hence take polynomial time in m. None of these factors equals R.

A period D_i is a product of at most four such primes: at most three edge factors and one private factor. Thus D_i is numerically polynomial, not just polynomial in bit length. Construct the two phase representatives r_(i,0),r_(i,1) by the same CRT as before. On the private factor use 1 and 2, where the private factor can be required greater than 5 by restricting the initial mod-R residues to omit 3 and 5; there is room because R>m+5. The four phase states are distinct. Private factors create no cross-vertex edges.

## 2. Embed all prescribed orders with a single multiplier

For each vertex use the progression q_i=1 mod D_i together with q_i=c_i mod R, where the c_i are distinct nonzero residues mod R. These congruences are compatible and coprime to their combined modulus because gcd(D_i,R)=1. By Linnik, a prime q_i exists of size polynomial in the 3-SAT input, and the differing c_i make the primes distinct. Find them by deterministic search and trial division. They are odd, since D_i>2.

In each field, compute a primitive root g_i by enumerating candidates and checking prime factors of q_i-1 by trial division; even this simple method is polynomial here. Put a_i=g_i^((q_i-1)/D_i) mod q_i. It has exact order D_i. Use one CRT step over the spatial primes to produce a with a=a_i mod q_i for all i. Although a itself need not be numerically small, its bit length is polynomial.

Set W_i to the two traces of a_i raised to the two phase representatives. Over the field, for nonzero x,y,
`x+x^(-1) = y+y^(-1)` iff x=y or x=y^(-1), since their difference is (x-y)(x-y^(-1))/x. Thus the i-th trace window accepts exactly the two reciprocal phase pairs in the original gadget. The reduction preserves the set of times modulo lcm(D_i), not just whether a witness exists.

## 3. Complexity and scope

A time less than the product of the (q_i-1) suffices whenever there is a solution and has polynomial bit length; direct modular powers check it. The prime-field problem is therefore in NP, and the preceding deterministic construction proves hardness. No claim is made that a single observed value can be decoded in polynomial time from arbitrary field input without effective phase data. The one-pair polynomial theorem starts from the exponent residues. The separation established here is that the two-pair hardness survives actual finite-field realization, despite the different moduli sharing a single multiplier.

The bounded degree makes the prime embedding possible within a polynomial-size numerical search. Without that step, a polynomial bit-length period might itself be exponentially large, and invoking a least-prime bound would not justify a polynomial reduction.
