# Actual Collatz can remain in one absolute odd shell for arbitrarily long

For every N>=1 there is a positive odd seed x such that its first N accelerated odd Collatz iterates strictly exceed x and remain in its SAME absolute binary shell [2^H,2^(H+1)). The seed can be taken with H=2S+ceil(log2(N+1))+4, where S=floor(N log2 3). Thus a linear number of seed bits suffices. This is a finite dwell-time obstruction, not a divergent orbit and not an estimate for intermediate even vertices.

Set S_i=floor(i log2 3), S_0=0. Prescribe odd valuations a_i=S_i−S_(i−1) in {1,2}. Every such sequence has exactly one odd starting residue modulo 2^(S+1): recursively solve the final oddness congruence 3^N x+C_N≡2^S modulo 2^(S+1), with C_i=3C_(i−1)+2^S_(i−1), C_0=0. For any earlier i the higher terms in C_N are multiples of 2^(S_i+1) except the first later term, which is an odd multiple of 2^S_i. Hence the final congruence enforces oddness at the earlier prescribed stage as well. Equivalently each prescribed next valuation selects exactly one refinement of the current cylinder.

The prefix multiplier P_i=3^i/2^S_i is strictly between 1 and 2. Its dyadic grid makes it at most 2−2^(−S). At every legal odd step,

    x_i = P_i (x + (1/3) sum_(j=0)^(i−1) 1/P_j).

The correction inside parentheses is at most N/3. Choose the legal representative x in [2^H,2^H+2^(S+1)) (a complete dyadic residue interval). Put B=2^(S+1)+N/3. Then

    x < x_i < (2−2^(−S))(2^H+B) < 2^(H+1).

For the last strict inequality use 2^(H−S)>2B, immediate from the stated H. The same proof works at any larger H. Thus no uniform bound on odd-shell residence can depend merely on the fact that shell variation is zero.

## Near-neutral marked checkpoints (a complementary guarantee)

To keep a prescribed interior mantissa cell at many checkpoints rather than force all intermediate odd vertices into one shell, take an arbitrarily large lower convergent L/r to log2 3 and the repeated floor word a_i=floor(iL/r)−floor((i−1)L/r). Its packet multiplier λ=3^r/2^L is >1 and tends to one. Every prefix multiplier for q repeats is in (1,2λ^q); the actual affine correction is at most qr/3 inside the multiplied bracket. Fix an odd modulus M=3^v M0. The block F(x)=(3^r x+C)/2^L is an affine permutation mod M0; F^j is the identity for j=M0 φ(M0), since φ(M0) iterations make its linear part one. At 3^v use its fixed residue. With a fixed finite checkpoint count, choose q to provide a spare repeated packet, choose a convergent long enough that λ^q is within the prescribed interior margin, and then pick x in the parity cylinder and odd CRT class sufficiently large and sufficiently far inside that mantissa cell. The shared future parity word determines the same fixed budget of low bits at those checkpoints, and its first two valuations 1,2 give v2(x+1)=2. All chosen checkpoint heights grow while staying in one absolute shell and one leading-digit cell. With λ^q close enough to one and x large enough, the whole odd run has ratios <2+ε. These two guarantees are distinct: this marked variant does not claim all its interior vertices are in the checkpoint shell.

Independently replayed fixture: r=53,L=84; repeat nine packets. Write C for the carry of all 477 odd steps and x0 for the residue 0<=x0<2^757 solving 3^477 x0+C≡2^756 mod 2^757. The seed x0+704514·2^757 gives after 0,4,8 packets the same bit length 777, leading bits 101011, low byte 251 and residue 1 mod 5. Relative heights truncated to six decimals are 1.000000, 1.008387, 1.016845. All 477 valuations and all strict comparisons to the seed were replayed with BigInts.

Archive: [marked physical first-hit audit](https://github.com/eliottcassidy2000/math/commit/cb00091b2d1242d962a51945a451790610323014), [run-length-uniform switch law](https://github.com/eliottcassidy2000/math/commit/674d847518e5d2b54be1b993230cbf80b618df6d), and [guarded target renewal](https://github.com/eliottcassidy2000/math/commit/3b06ea76dbac3828fb44582a04cff469af62cd91) supply the real cylinder, prefix order, and spare lookahead respectively.
