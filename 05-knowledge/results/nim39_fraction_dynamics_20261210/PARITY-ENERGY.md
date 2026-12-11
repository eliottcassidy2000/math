# Permanent Collatz four-coin planes and exponential decay of their density

Let T be accelerated ordinary Collatz, T(n)=n/2 on even n and T(n)=(3n+1)/2 on odd n. Let Q_h record the first h parity bits, starting in bit zero. The recurrence also defines a map Q on 2-adic integers whose reductions are Q_h. The losing four-coin Welter positions in the h-bit strip are exactly the affine planes in the binary vector space V_h of h-bit strings. Addition inside that vector space below is XOR. [Four-coin theorem and parity recurrence](FOUR-COINS.md) · [Bernstein and Lagarias, the 3x+1 conjugacy map](https://websites.umich.edu/~lagarias/doc/bernstein.pdf)

## A permanently preserved plane containing 19

**CITED inheritance.** The two underlying trajectory merges are classical consecutive-height families. LaDue records the cases 8k+4/5 and 16k+2/3 in Corollaries 5.1–5.2 and relates the construction to Garner's Theorem 1. The repository's equal-weight offset sieve already uses the second merge explicitly, including its first applicable delay-record exclusion at 19. Here those merges give constant XOR differences of the *entire parity codes*. The uniform density estimate below uses a separate fourth-moment argument. [Garner, *On heights in the Collatz 3n+1 problem*](https://doi.org/10.1016/S0012-365X(85)80020-0) · [LaDue, Corollaries 5.1–5.2 and Remark 5.3](https://www.fq.math.ca/Papers1/56-2/ladue121517.pdf) · [Forward coalescence sieve, equal-weight row](../collatz_record_coalescence_sieve_20261129/README.md)

**PROVED.** The two identities

    Q(8k+4)  xor Q(8k+5)  = 5,
    Q(16k+2) xor Q(16k+3) = 9

hold for every 2-adic k, hence at every finite precision after reduction. In the first row the first three parity words as integers are 4 and 1. Both trajectories are at 3k+2 after these three steps. In the second row the words are 10 and 3. Both trajectories are at 9k+2 after four steps. All later bits therefore cancel, without any assumption about the subsequent orbit. Taking two distinct nonnegative k in either row gives a four-coin plane whose image stays a plane at every precision distinguishing its four coins. In particular **{2,3,18,19}** survives at every h≥5. After four steps the pairs (2,3) and (18,19) meet separately at 2 and 11. Scaling all four integers by 2^j gives another permanent plane by Q(2x)=2Q(x).

These are the only primitive synchronizations of an even integer with its immediate odd successor whose two parity words each contain at most two ones. Here “primitive” means first identical affine tails on the entire residue cylinder. To see this, let a word of length t have ones at i₁<…<i_m and put B=sum of 2^(i_j)3^(m−j). On its cylinder, 2^t T^t(n)=3^m n+B by iteration. An even residue r and its odd neighbor r+1 have equal affine tails exactly when their one-counts agree and B_even−B_odd=3^m. A shared final parity bit can be stripped because the corresponding affine branch is injective. For one odd step the equation is 2^a−1=3, so a=2. For two odd steps it is

    3·2^a + 2^b − 2^d = 12,        1≤a<b, d≥1,

where the odd neighbor has ones at 0,d. If a<d, valuations give a=2 and b=d, a shared final one after the earlier synchronization (trailing common zeros can already be stripped). If d<a, valuations force d=2 and then 3·2^a+2^b=16 is impossible for a>2. If a=d, the equation is 2^(a+1)+2^b=12, giving (a,b,d)=(1,3,1). Zero ones are impossible because the neighbor is odd. This proves the two-word classification. The unrestricted first-meeting problem permits larger one-counts.

At the actual integers, the accelerated paths are 18 → 9 → 14 → 7 → 11 and 19 → 29 → 44 → 22 → 11. Their parity words are 10 and 3 in least-significant-bit-first encoding, giving the shared XOR 9. Together with the pair 2 and 3, they furnish the four-coin plane.

## Mixed energies of four different sections

**PROVED with FINITE-EXACT constant.** Choose X,Y,Z independently uniformly from V_h and set W=X xor Y xor Z. Write p_h for the probability that the four Q_h outputs have zero XOR. For every pair of nonnegative integers h,t,

    p_(h+t) ≤ p_h M_t,              M_(h+t) ≤ M_h M_t,

where M_t is the largest such probability among F(x)=Q_t(ax+b) over odd a and all b modulo 2^t. In particular

    p_h ≤ (1537/16384)^floor(h/8) = O(2^(−δh)),
    δ = log₂(16384/1537)/8 > 0.426.

**Proof.** Fix the four h-bit low prefixes of the inputs, and write each full input r+2^h u. Their three free upper tails remain independent and uniform, with the fourth their XOR. On a fixed low prefix, h steps give T^h(r+2^h u)=3^m u+T^h(r), with m the number of odd steps. Thus each upper output is a section F_i(u)=Q_t(a_i u+b_i) with odd a_i, for possibly four different sections. This stays true if the starting map was Q_(h+t)(ax+b): the affine preprocessing first gives a fixed low residue with an upper part au plus a fixed carry. The output can pass the full test only if the low prefixes have passed it.

For maps F_i on V_t (size N), write W_i(s,v)=N⁻¹ sum_x (−1)^(s·x+v·F_i(x)), using the binary dot product. The probability of passing a mixed test on the upper tails is

    (1/N) sum_(s,v) W_1(s,v) W_2(s,v) W_3(s,v) W_4(s,v).

Expand both zero-sum indicators on four initially independent input variables and condition on input XOR zero, an event of probability 1/N. Hölder now bounds the display by the geometric mean of the four unmixed probabilities, each at most M_t. This is uniform over every low-prefix choice that passed. Averaging gives both submultiplicative inequalities. ∎

The finite constants are obtained from all N²/2 integer-affine sections, with N=2^t. For each F count c(d,y)=#{x : F(x) xor F(x xor d)=y}. The unmixed numerator is exactly sum_(d,y) c(d,y)²: choose a common input difference and a common output difference for two ordered pairs. The denominator is N³. This counts repeated coins as well.

| t | Unmixed numerator for Q_t | Maximum numerator | Number attaining maximum | Denominator |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 320 | 512 | 16 | 512 |
| 4 | 1,984 | 2,560 | 64 | 4,096 |
| 5 | 10,688 | 12,800 | 256 | 32,768 |
| 6 | 56,512 | 64,000 | 528 | 262,144 |
| 7 | 274,880 | 326,144 | 16 | 2,097,152 |
| 8 | 1,312,960 | 1,573,888 | 16 | 16,777,216 |

The simple extrapolation M_t=(5/8)^(t−3), valid at t=3,4,5,6, fails at t=7. The proof uses the exact eight-bit maximum. The [completed 13-bit census](SECTION-SEARCH.md) improves the scalar all-depth exponent to $0.5585845137\ldots$. Retaining the [slope through the next block](SLOPE-TRANSFER.md) gives a uniform exponent of at least $0.57158748885$ at block width twelve with the joint corner weights. Any fixed prefix can instead use its observed probability p_r followed by a product of block maxima for the remaining bits.

## Consequences for genuine planes and affine agreement

**PROVED.** Let P_h be the survival probability of a uniformly random four-point plane in V_h, h≥2, and N=2^h. Degenerate quadruples have probability e_h=3/N−2/N² and always survive. The nondegenerate ordered choices represent each affine plane 24 times. Hence

    P_h = (p_h−e_h)/(1−e_h) ≤ p_h.

There is also a uniform lower bound P_h≥3/(N−1): every plane containing the top-bit direction is preserved. A parity-code permutation commutes with toggling that bit by the triangular parity recurrence. The fraction of planes containing any specified nonzero direction is 3/(N−1), since each plane has three directions and all directions occur equally often. These finite top-bit planes and the two permanent cylinder families above give different mechanisms of survival.

For Haar-independent 2-adic X,Y,Z and W=X xor Y xor Z, the probability of zero output XOR at *all* bits is zero. The finite success events decrease with h and their probabilities decay exponentially. This is an almost-everywhere statement about parallelograms; the permanent family proves that individual infinite-prefix identities exist.

If a binary-affine map L agrees with Q_h on a subset S of density d, at least |S|⁴/N ordered zero-XOR quadruples lie inside S. Indeed the N counts of representations of a difference as x xor y with x,y in S sum to |S|², so their squared sum satisfies this bound by Cauchy–Schwarz. Each such quadruple survives. Consequently d≤p_h^(1/4), uniformly over *all* affine L. If S itself is an affine flat, it contains |S|³ ordered zero-XOR quadruples, giving the sharper density bound p_h^(1/3). Thus positive-density agreement is impossible in the limit. No total stopping-time hypothesis enters these estimates.

**Reproduction.** From the repository root compile and run the exhaustive counter:

    c++ -O3 -std=c++17 05-knowledge/results/nim39_fraction_dynamics_20261210/parity_energy.cpp -o /tmp/nim39-parity-energy
    /tmp/nim39-parity-energy
