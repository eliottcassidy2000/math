# Which single Nim-bit edits produce exactly two Collatz parity flips?

Let D_d(x)=Q(x) xor Q(x xor d) for the ordinary accelerated Collatz map on Haar-random 2-adic x. This note computes every atom with a power-of-two input mask and a two-bit output mask. The consecutive-input merger families have classical provenance in Garner and LaDue. Here the measured quantities are the full output-bit syndrome, its probability, and its dependence on the position of the edited input bit. [Garner, *On heights in the Collatz 3n+1 problem*](https://doi.org/10.1016/S0012-365X(85)80020-0) · [LaDue, Corollaries 5.1–5.2 and Remark 5.3](https://www.fq.math.ca/Papers1/56-2/ladue121517.pdf) · [Repository coalescence sieve](../collatz_record_coalescence_sieve_20261129/README.md) · [Reverse finite-edit criterion](TAIL-EDITS.md)

## All valuations

**PROVED.** Let k≥0, d=2^k. A two-bit output must be d(1+2^j) for j≥1 by preservation of the first differing bit. The probability for j=1 is zero. For every j≥2 it is exactly

    2^(−k−j) × #{0 ≤ r < 2^k :
                   m even, t even, T^(j−2)(−(3^(m+1)+1)/4) = −1},

where m counts odd steps in the first k steps from r and t=T^k(r). The negative input in this test is an ordinary integer. A negative cycle may prevent absorption at −1 permanently. No Collatz convergence assertion is used.

**Proof.** Fix the shared raw prefix r. The higher input pair may be written in either order as r+2^k(2u), r+2^k(2u+1), with u Haar. At time k the pair is y=2·3^m u+t and y+3^m. Label the odd member O and the even member E. Their signed difference D=O−E equals 3^m when t is even and −3^m when t is odd.

To differ in parity bits only at local times 0,j, their respective length-(j+1) words must be 1v0 and 0v1 with a common middle word v of length j−1. They must reach the same value at that time, since the infinite parity code is injective. If v has b ones at positions i₁<…<i_b, put B_v=sum_l 2^(i_l)3^(b−l), so T^(j−1)(x)=(3^b x+B_v)/2^(j−1) on its cylinder. The offsets for 1v0 and 0v1 are 3^b+2B_v and 6B_v+2^j. Both slopes are the same. Thus equality is equivalent to

    4 B_v + 2^j − 3^b = 3^(b+1) D.

For j=1 this gives 1=3D. For j≥2, reduction modulo four forces D=(−1)^m3^m. Define the integer z=−(1+3D)/4=((−3)^(m+1)−1)/4 and L=j−2. The equation becomes B_v=−3^b z−2^L. The unique low input address for v is −3^(−b)B_v mod 2^(L+1), which must be z+2^L mod 2^(L+1). Consequently its first L parities are exactly those of z and its last parity is opposite to the actual next parity of z. This determines v uniquely before any equality test.

Applying the affine formula for v formally to z must give −1/2. Set t'=T^L(z). If t' is odd, the forced opposite branch gives t'/2, which equals −1/2 precisely at −1. If t' is even, the opposite branch gives (3t'+1)/2, which cannot equal −1/2 for integral t'. This proves equivalence with T^L(z)=−1. For odd m, z is positive and that is impossible. For even m, D must be positive, so t must be even and z=−(3^(m+1)+1)/4.

Conversely, when the test succeeds, the determined word v satisfies the offset identity. Choose E in the unique residue for word 0v1. The same identity ensures E+D is in the residue for word 1v0 and both affine endpoints agree. Conditional on r, the even E runs uniformly over even residues at this precision, so the probability is 2^(−j). Averaging over r proves the formula.

## What 19 and 61 do

At k=0 only m=0 occurs, with z=−1. Thus every j≥2 contributes atom 2^(−j) and these are all the two-bit atoms. Exactly **half of the adjacent-input edits** change exactly two parity bits. The lower even member lies in the sole class

    2^(j−1)(−1)^(j−1) − 2  mod 2^(j+1).

Indeed the odd member begins with j−1 ones and two zeros. In particular j=2 and j=3 recover the pairs 8u+4/5 and 16u+2/3, including 18 and 19. The entire contribution of these atoms to the limiting adjacent derivative collision probability is sum_(j≥2) 4^(−j)=1/12.

Among the even odd-step counts, m=2 gives z=−7 on the cycle −7,−10,−5. At m=4 the test starts at **−61** on the cycle

    −61, −91, −136, −68, −34, −17, −25, −37, −55, −82, −41, −61.

Both counts are therefore excluded for every j. At m=6 the test starts at −547. Its consecutive iterates are

    −547, −820, −410, −205, −307, −460, −230, −115, −172,
    −86, −43, −64, −32, −16, −8, −4, −2, −1.

This count first permits a two-bit output at separation **j=19**. Precisely one k-bit raw prefix has zero odd steps (r=0). At k=6 precisely one has six odd steps (r=63, t=728). It follows that through k=5 the atom is 2^(−k−j), while at k=6 it is

    Pr[D_64 = 64(1+2^j)] = 2^(−6−j)(1+[j≥19]),       j≥2.

At the new m=6 gate an explicit pair is 30,125,247 and 30,125,311. They differ in raw bit 6, their 26-bit itinerary XOR is 64(1+2^19), and after those 26 steps both are at 238,565 with equal odd counts.

These two integers record specific negative-orbit obstructions and first passage. They need no identification between a Snaky placement and a Collatz input.

## Direct forward energy brackets

**PROVED.** For a fixed forward input edit d and R with d<2^R, enumerate each raw prefix x<2^R against x xor d. Bin the pair by z=Q_R(x) xor Q_R(x xor d). Let A_z count prefixes where the two time-R tails **and** odd counts agree, and B_z count the other prefixes in that bin. Write C⁺_∞(d) for the probability of an exact derivative collision between two independent Haar inputs. Then

    (sum_z A_z²)/4^R ≤ C⁺_∞(d) ≤ (sum_z (A_z²+B_z²))/4^R.

On an A-prefix both affine sections coincide, giving the full finite mask z. On a B-prefix their affine tails are distinct functions of the shared upper raw input. They can agree at at most one point, so almost surely the ultimate mask has an additional high bit. A B-prefix thus contributes no collision with an A-prefix of the same bin. Different bins cannot collide at all. This proves the bracket. The qualitative equal-time absorption theorem implies that the brackets approach the same limit as R increases; no rate from that theorem is needed here. [THM-4581, corrected Haar coalescence](../../../01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md)

At R=16, d=1 the exact endpoints are 358,075,252/4^16 and 358,683,000/4^16. In particular the limiting collision is **strictly greater than 1/12**. The excess measures precisely the collision contribution of masks with at least four bits, since every finite positive-mass forward mask has even weight by equal odd counts at merger. A direct extra atom occurs at x=368/369 mod 512, whose nine-bit words are 112 and 261 with three ones each and common endpoint 20. Their XOR is 373. At d=2 the bracket numerators are 91,084,536 and 92,178,784 with the same denominator.

Even/odd input decomposition also gives C⁺_∞(2d)>C⁺_∞(d)/4 for each nonzero finite d. On the even half the nonzero atom distribution is that of 2D_d. On the odd half it is 2 times the derivative of u↦Q(3u+2) at d. This second distribution is atomic with total mass one: on each low cylinder the two arguments differ by a fixed ordinary integer, so the cited coalescence theorem applies. Squaring the equally weighted mixture gives the strict inequality. The general all-valuations formula above yields additional explicit contributions when the negative orbit test admits other weights.

**Reproduce** from the repository root:

    python3 05-knowledge/results/nim39_fraction_dynamics_20261210/check_two_flips.py

[Forward atom and bracket replay](check_two_flips.py) · [Inverse carry law and moving-direction benchmark](INVERSE-DERIVATIVES.md)
