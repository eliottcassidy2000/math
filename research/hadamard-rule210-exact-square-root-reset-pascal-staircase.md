# A sharp square-root common-drive reset for Rule 210, compiled by Pascal parity

22 December 2026. This is benign directional cellular-automaton mathematics. It concerns a different nonlinear edge-permutive gate than Rule 30, driven by the constant zero word; neither an impulse-center theorem nor a statement about any randomness generator.

**Theorem.** In the physical directional inverse stack for elementary Rule 210, the smallest depth at which a finite zero-driven emitted waveform can have a 1 at time L>=1 is exactly

    A(L) = floor(L^2/4)+1.

Consequently zero drive synchronizes every physical initial stack of k layers to the all-zero state at exactly

    R(k) = ceil(2 sqrt(k))+1

letters. In particular the common-drive bound is sublinear, whereas fair distributional mixing in this gate is a separate experiment (the seminar's 2k law). State and input complementation gives the corresponding exact constant-one-drive theorem for Rule 180. No claim is made here that every optimal arbitrary drive has this length.

The phenomenon is proved by combining two structures: the lower bound is a nested pair-of-rises obstruction, and attainment uses a Pascal controllability compiler that is exactly Rule 90 on one parity staircase.

## Definitions and exact lower bound

The state of an inverse gate is its last two emitted bits (older,newer). For a raw bit b, the new emitted bit is

    b XOR ((1-older)*newer).

The left-permutive rule is f(l,c,r)=l XOR ((1-c)*r), Wolfram number 210 (lower nibble 2, upper nibble 13). Let z_(i,t) be the emitted bit at layer i, time t>=1, and give each layer its own arbitrary initial pair z_(i,-1), z_(i,0). Then z_(0,t)=0 and the exact recurrence is

    z_(i,t) XOR z_(i-1,t) = r_(i,t-1),
    r_(i,j) = (1-z_(i,j-1))*z_(i,j).

Here r is the named horizontal rising edge. The recurrence is valid at every t>=1; at j=0 the two bits defining the rise are the initial pair.

**Spacing lemma.** If r_(s,j)=1 and r_(u,j+1)=1 with s<u, then

    u-s >= floor(j/2)+1,   j>=0.

Proof by induction on j. At j=0,1, distinct row indices give the bound. For j>=2, the first event has z_(s,j)=1 and z_(s,j-1)=0; the second has z_(u,j)=0. Thus at a first intervening row v in (s,u], column j changes 1 to 0. The recurrence forces r_(v,j-1)=1. Hence z_(v,j-1)=1, z_(v,j-2)=0. Since r_(v,j-2)=0, the bit z_(v-1,j-1) was already 1. It was 0 at row s, so some row w in (s,v-1] turns it to 1; that transition forces r_(w,j-2)=1. We have extracted the consecutive rise positions j-2,j-1 at rows w<v. By induction, v-w>=floor((j-2)/2)+1, and w>=s+1. Therefore u-s>=floor(j/2)+1. This is a literal recursive two-column/one-depth obstruction; no stochastic premise.

For any physical start, call the first layer at which column t is nonzero i_t, if it exists. A first 1 at t>0 must be accompanied by a rise at t-1 in that same layer, since the previous layer's bit at t is zero. This forces the first 1 at t-1 to have occurred already. Columns t and t+1 cannot both first activate at the same row: activation at t forces bit t-1 equal to 1, whereas activation at t+1 requires a rise at t (bit t-1 equal to 0). Therefore i_(t+1)>i_t. Apply the spacing lemma to the rises at t-1 and t respectively:
    
    i_(t+1)-i_t >= ceil(t/2).

The first column requires at least one layer. Summing gives i_L>=1+sum_(t=1)^(L-1) ceil(t/2)=1+floor(L^2/4). This is uniform over ALL starts, including starts selected independently at every layer. In particular a rightmost nonzero bit cannot jump past the staircase boundary.

## Constructive attainment: a literal Pascal compiler on a parity shore

Define W_L to be the alternating binary word of length L ending in 11 (for L=1 take 1). Equivalently it has a zero at positions of the same parity as L up to L-2, and ones elsewhere. E.g. W_7=0101011 and W_8=10101011. Regard each word as followed by an infinite zero tail.

A direct passage reduces a proposed upper emitted word w to its lower raw word by

    U_t = w_t XOR ((1-w_(t-2))*w_(t-1)).

The two left bits of w are free physical initial conditions for that layer. Thus a sequence of direct passages ending in the zero waveform is an actual inverse-stack witness, not just an abstract word rewrite.

First W_1 descends to zero in one passage by taking its left pair (0,1). For every L>=1, W_(L+1) descends to the all-ones word of length L in ONE passage. If W_(L+1) starts with 1 take the left pair (1,0); if it starts with 0 take (0,1). Interior alternating pairs toggle every zero to one, and the last 11 causes the final cell to drop to zero. The zero tail remains zero.

Now send the all-ones word of length L to W_L using
    
    m = floor((L-1)/2)

further direct passages. Keep all positions of parity opposite to L equal to one. On the same parity as L, up through L-2, represent zero positions by an m-cell binary vector q (zero means occupied). The zero-indicator update is exactly

    q'_1 = q_1 XOR b,
    q'_j = q_j XOR q_(j-1), j>=2,

where b is a freely available boundary bit. If L is even realize b using left pair (1,1-b); if L is odd use (1-b,1). In either case the other parity remains one. In m passages, starting q=0, an injection at step s reaches at most position m-s+1, and reaches that final position with coefficient one. Thus the control-to-final-state matrix is triangular with unit pivots and gives every m-bit target.

For the all-one target q(x)=1+x+...+x^(m-1), write the update as multiplication by 1+x and injection b. The control polynomial is obtained by the involution x -> 1+x over F_2:

    q(1+x) = ((1+x)^m+1)/x.

Therefore the explicit control at time s=1,...,m is b_s = binom(m,m-s+1) mod2. ***The boundary code is literally a reversed Pascal/Sierpiński row***, not a coincidence of triangular counts. No zero spills beyond its assigned m cells, and both trailing ones and the zero tail are preserved.

Altogether W_(L+1) descends to W_L in exactly 1+m=ceil(L/2) passages. Iterating to W_1 and then zero yields the bound with equality. This completes the proof at every L, rather than extrapolating the finite simulation. The lower-bound recursion and upper-bound Pascal compiler operate on the same physical waveform and left boundary choices.

## Exact reset time

At depth k the maximum possible last nonzero time over all layers is the greatest integer L with floor(L^2/4)+1<=k. This is ceil(2 sqrt(k))-1. After two more letters both stored bits in every layer are zero. Conversely the witness W_L at its attaining depth (which is <=k) is nonzero at time L and still has a nonzero older state at L+1. Since the all-zero stack remains fixed under raw zero, common-drive synchronization cannot happen earlier. This proves R(k)=ceil(2 sqrt(k))+1.

An exact replay [JavaScript](https://github.com/eliottcassidy2000/math/blob/5a411271842ff1ab3188961a4eff81ed203ad8a2/research/hadamard-rule210-square-root-zero-drive-pascal-compiler.mjs) independently constructs W_(L+1)->W_L for L<=256, propagates every finite physical waveform for k<=122 (312,138 distinct waveforms at depth122, maximum support22), and verifies the single-layer language below. The formula gives depth122 reset24; depth1,000,000 reset2001. The latter is a corollary of the proof, not a million-layer simulation.

## Complementary single-layer reset and hidden kernel type

For Rule210 (4-state gate), the minimal synchronizing factors are exactly 0(11)^r 0b, r>=0, b any bit. In contrast with Rule30's 0 1^(3r+1) 0b, this is an even-run return. The image subset after the first zero and the following bit reduces to a two-state pair. In bitmask notation the reachable non-singleton subsets and transitions are:

    15 -> (13,14)
    14 -> (13,14)
    13 -> (5,10)
    10 -> (12,12)
    12 -> (5,10)
     5 -> (1,2)   [either next bit resets].

If ones have IID probability p and zeros q=1-p, wait for a first zero, then an even one-run ending in zero, then one more bit. The reset-time probability generating function is q^2 z^3 / ((1-pz)(1-p z^2)), mean 3/q and variance 5p/q^2. At fair input this gives mean6 and variance10. The unweighted nonreset count has series (1+z)/((1-z)(1-2z^2)), so counts are 3*2^(n/2)-2 for even n and 2^((n-1)/2+2)-2 for odd n. All words of length>=1 with rank3 either are all ones or end in their first zero, so exactly two such words per length.

The kernel partition of the four initial states encodes an extra bit: after first rank2 at a word 1^t 0b, block sizes are 2+2 iff t is odd, otherwise 1+3. This survives every subsequent nonreset step because an image map of rank2 staying rank2 is injective on the two live states. The balanced probability at the initial rank2 event is p/(1+p). At large observation lengths conditioned on surviving rank2, it tends to p/(1+p) along EVEN lengths, 1/2 along ODD lengths. Derive this via residual waiting law q z/(1-pz^2): if age h after rank2, survival probability is p^ceil(h/2). Summing q p^t over the two parity classes with that survival multiplier gives the limits. For fair words the two limits are 1/3 and 1/2.

Rule30 has the contrasting rank2 partition 2+2 iff the number t of leading ones before the first zero is 2 mod3; the corresponding probability at birth is p^2/(1+p+p^2), 1/7 at fair input, even though its rank-only statistics forget this mark. The all-16 left-permutive masks split at the single-layer level into affine nonmergers, constant two-step resetters, memory-one rank2 gates, and two nonlinear conjugate kernel families: 30/120/135/225 with the three-run obstruction, and 45/75/180/210 with the two-run obstruction (complement input symbols as appropriate). The constant-stack drives distinguish gates even within one family, so these are not identical dynamical systems.

## Archive bridges

- [March staircase Young/source-sink boundary stripping](https://github.com/eliottcassidy2000/math/commit/83ad66be0d84e132a8e54696b25556fa5bc820a5) removes the two outer levels of the actual staircase. Here the rise-spacing induction moves two columns left while charging an extra depth, leading to the alternating triangular sum 1,1,2,2,3,3,...
- [December round and solid Pascal windows](https://github.com/eliottcassidy2000/math/commit/29a227c5699e45cb1f2e3036cfbc7bc905dc0f42) related the named free-arc triangular address to Rule90. Here Pascal appears as an explicit inverse control basis on the same parity shore.
- [Prime flip Pascal mass rectangle](https://github.com/eliottcassidy2000/math/commit/2f2e661c5cba5dba1df4f7748af95bacc5042191) keeps true and hypothetical marked parity data separate. Here all boundary choices really are permitted physical initial states; that is why the exact upper construction goes through, unlike unfounded transfer to actual consecutive primes.
- [Neményi's Rule30 exact reset language](https://github.com/eliottcassidy2000/math/blob/f87d56ffe503d813ef9de6331c584d302d17447e/research/nemenyi-rule30-exact-reset-language-biased-waiting-time-law.md), and [Gauss's stack mixing](https://github.com/eliottcassidy2000/math/blob/684c144f9db6b21a92e1b54d4f87966d7158049e/research/gauss-rule30-inverse-reset-language-and-linear-mixing.md) are the immediate comparisons. Unlike the long rare-noise Rule30 cycles, the neighboring Rule210 has a provable rapid reset under a fixed constant drive. This does not imply an all-depth Rule30 singleton theorem or the three Rule30 prizes.
