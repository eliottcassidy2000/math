# Smooth denominators in the eleven-step Collatz grammar cannot share an entrance

Set P=2187, Q=2048. Center the positive-sign eleven-step shortcut at its reflected-cycle point by x=128w−17. The two macro maps become
```
    Q w' = P w+e,  e in {0,1}.
```
Call a macro closed if both w and w' belong to Z₂. This imposes one of the two exact input residues 0 and −1/P mod Q. Each such residue implies the actual corresponding eleven shortcut parities on x, by the parity residue test. We use the smooth starts w_0(M)=5/P^M for positive even M, which are rational but are initially near the negative plus-rail cycle in x.

**Results.** Every finite word starting in 1 has an even M residue lane. Nevertheless distinct starts have no shared closed macro boundary before either has entered the integers, and their first integer entrances, when reached, are distinct. Any entrance occurs at depth M with M>=76. These results do not rule out a single smooth witness at large M or meetings after integer entrance or inside a block.

### Residue supply and integer entrance

The first allowable odd residue is −1/P ≡5 mod 8, so it selects exactly even M among w_0(M). Each length-K word beginning in 1 specifies one residue modulo Q^K in that same coset by repeated affine inversion. Since v₂(P²−1)=3, the even powers of P (or their inverses) fill 1+8Z₂ to every finite precision. Thus every such finite word has one even M lane modulo 2^(11K−2). This does not hold with one M fixed across all words.

For j≤M write w_j=N_j/P^(M−j). The closed recursion gives N_(j+1)=(N_j+e_j P^(M−j−1))/Q, an integer because w_(j+1) is 2-adically integral. This keeps the numerator a unit mod 3 at all j<M. The denominator at these depths is exactly P^(M−j), and any surviving path first enters positive integers in w at j=M. Since w stays positive, the corresponding x_M, if reached, is an ordinary positive integer at least 111. The upper envelope
```
    w_M <= 5/Q^M + ((P/Q)^M−1)/139
```
is strictly below 1 for even 2≤M≤74. An exact check is 695+P^M < 140 Q^M for each of the 37 even M in this interval.

### No shared boundary or first entrance

For M>N≥2 both even, suppose macro times j,l give the same nonintegral boundary or give the two first entrances. Exact denominators force j−l=M−N. Before entrance put R=M−j=N−l≥1. Iterating modulo P^R gives N_j≡5 Q^(−j), and the same for the other numerator. Equality requires ord_P(Q) | j−l. At first entrances, reducing the respective recurrences mod P instead gives the updates
```
w_M = 5 Q^(−M) + e_(M−1) Q^(−1) mod P,
w_N = 5 Q^(−N) + e_(N−1) Q^(−1) mod P.
```
Since M,N are even, equality mod 3 first identifies the terminal e bits, and equality mod P again forces ord_P(Q) | j−l. Here ord_(3^7)(2^11)=2·3^6=1458, as 2^11≡−1 mod 3 and v₃((2^11)^2−1)=1.

The lag is therefore at least 1458. For l>=1, with ρ=P/Q, the first digit 1 gives w_j≥ρ^(j−1)/Q, while w_l≤(5/P²+1/139)ρ^l. These do not meet, since ρ^(1457)>Q(5/P²+1/139) already by Bernoulli's inequality. At l=0 the smaller-time state is at most 5/P²<1/Q, which is again less than the larger-time state. This completes both noncollision claims. In the previous three-step model only a two-step ternary clock was available near entrance; the eleven-step multiplicative order rules out the entire residual lag range at once.

Random Plasma draw: [profile endpoints, L1–55](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L1-L55) distinguishes identical short-return lengths from identical product corrections. Our join uses literal equality, not equal correction or equal residue alone. Three random archive draws: [the Cayley–Dickson sign circuit](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session168_computational_structures_20261103/cayley_dickson/NOTE.md) retains signs under a faithful update, [carry read heads](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session172_memory_dynamics_20261103/carry/NOTE.md) separate affine deposits from their slopes, and [527 composition](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session173_modular_clocks_20261103/counts527/RESULT.md) distinguishes literal objects from weighted counts. None imports an existence or convergence claim. [Hardy's signed bypass](https://github.com/eliottcassidy2000/each-problem/commit/f64ea159062e79989f76dc8527d7c2a470e4fc65) is a useful opposite test because it allows changing signs and therefore escapes the fixed-rail entrance lock.
