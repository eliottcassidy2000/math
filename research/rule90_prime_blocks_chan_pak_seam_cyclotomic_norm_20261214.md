# One dyadic operator: prime packets, physical Chan–Pak seams and an integral norm

Use the atlas's [next-fold-bit card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-dyadic-rib-next-fold-bit.md) to separate the prime parity projection from the integer lift, and the [exact transitive-apex cut weights](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hardy_four_masks_fixed_transitive_apex_and_universal_mod4_obstruction_20261212.md) to test whether the same projection has a physical tournament effect.

## 1. One clock projects prime-label blocks at physical addresses

Write N=2^k, m=N/2^s, d=N/m. On the length-N cyclic binary register use the sheared Rule 90 operator D=1+S, where S shifts by one. Then in characteristic two

    D^(N−m) = J_(N,m) = 1+S^m+S^(2m)+...+S^((d−1)m).

Indeed (1+S)^(N−m)=(1+S^m)^(d−1), whose coefficients are all odd. Its image is exactly m-periodic masks (every such mask is reached by putting its block in just one input bank). For a packet of N consecutive odd primes, let the label lambda_i=0 or 1 according as p_i is 1 or 3 mod 4. The actual half-gap parities are D lambda, so the first m entries of J lambda are the actual Gilbreath half-gap parities at depth N−m−1. This accesses only windows inside the packet and needs **no cyclic closure of the prime data**. Each result is the XOR of the d equally addressed labels in the m-site blocks. This assertion is only about parity. In integer rows, the fold correction from a comparison of parents is twice its positive-part difference; the correction survives the lift to mod 4. The consecutive prime pairs (7,11) and (89,97) both give even half-gaps, respectively 2 and 4; the parity read cannot separate them.

## 2. The same projection imposes an exact physical seam law

Put the N mask bits b on the apex of a transitive N-vertex spine, with b_i=1 for apex-to-i. Impose b_0=1,b_(N−1)=0, giving a spanning directed cycle and thus strength. For the physical path count H, enumeration by two increasing runs (and the two endpoint insertions) gives

    C=(H−1)/2 = sum_(i<j) w_(j−i) b_i(1−b_j),
    w_1=w_2=1,  w_l=2^(l−2) for l>=2.

For clarity, the direct insertion count is H=2 plus the ascending transitions plus sum_(i<j) 2^(j−i−1) b_i(1−b_j); the number of descending transitions equals the ascending count plus one. This yields C above. Mod 2^s only l<=s+1 matters. If b=D^t x with t>=N−m, b is m-periodic. In the cyclic version every distance-l weight is counted a multiple of d=2^s (rotate by m), so modulo 2^s only the missing wraparound pairs remain:

    C == − sum_(l=1)^(s+1) w_l sum_(i=N−l)^(N−1) b_i(1−b_(i+l−N))  (mod 2^s).

We assume N>=4 and 1<=s<=k, so no distance exceeds N−1. This is a boundary formula for actual tournament counts, not a sampling model. In particular at s=1 every displayed wrap term vanishes for the strong endpoint marks: each comes from b_(N−1)=0 or ends at b_0=1. Hence at and after t=N/2 every strong board in this recursive family has H==1 mod 4. To cover all odd targets, a selector using that late Rule 90 rail alone cannot suffice. This is not a restriction on unrestricted tournaments.

## 3. The threshold is exact, with an early Gauss law

For the strong endpoint marks, C mod 2 is the cyclic quadratic q(b)=sum_i (b_i b_(i+1)+b_i b_(i+2)); as above the missing terms vanish. Write I=(z+1) in F2[z]/((z+1)^N) and identify D^t masks with V=I^t. The cyclic polar matrix of q multiplies by z^(−2)(z+1)^2(z^2+z+1), whose last factor is a unit. The ordinary cyclic dot orthogonal of I^t is I^(N−t) by the transpose of D. Thus for t<N/2−1 the radical on V is I^(N−t−2) and its polar rank is R=N−2t−2. The radical is already periodic modulo N/2, so q vanishes on it. It projects onto the two adjacent endpoint coordinates: a generator shifted to the first of these coordinates is triangular on the two slots, together with its next shift (translate the cyclic cut before reading the two consecutive coordinates). This is possible since the generator degree N−t−2 is at most N−2. Therefore conditioning on the strong endpoints does not change the law of q on V modulo the radical. For a uniform seed its normalized mod-four imbalance has magnitude 2^(−R/2); this follows by squaring the quadratic character sum, since only radical shifts survive the inner sum.

At t=N/2−1 the polar vanishes on V. Its generator is a contiguous block of N/2 ones and q of that generator is one: the counts at distances one and two add to 2(N/2)−3. On the periodic subspace I^(N/2), q is zero. That subspace can independently adjust the two boundary marks, so exactly half of the strong masks carry each residue at the threshold. For t>=N/2 the monochromatic mod-four law above takes over (eventually, at t=N−1, there are no strong masks). Thus it is not an artifact of the experimental examples that the phase flips from mixed to locked in one recorded update.

### The phase switch is a minimum-size physical bundle

At t=m−1 with m=N/2, the image consists exactly of masks whose second half is a copy or the complement of the first. Indeed D^m b=(1+S^m)b, and its values on I^(m−1) lie in the one-dimensional ideal I^(N−1) (the constant masks); dimension or the explicit generator gives both cases. The mod-four phase distinguished above is exactly copy versus complement. XOR the indicator of the contiguous block of indices 1,...,m. This changes one site in every opposite pair, leaves b_0 and b_(N−1) fixed, and flips the mod-four path count on **every** strong mask at the threshold. It is a physical bundle of exactly m apex-arc flips. No smaller bundle can switch these two phases: the difference of a copied and a complemented mask has one 1 in each pair. On four spine vertices the move 1010 -> 1100 takes 9 to 11. At larger widths a change by 2 modulo 4 does not imply a change of exactly 2; for example the width-eight move 11001100 -> 10110100 takes 165 to 151. This makes the absolute-count step of a Chan–Pak selector precise rather than assuming it from the residue switch.

## 4. What the integral lift can and cannot do

The same J exists over R_N=Z[z]/(z^N−1) as the trace from the rotation subgroup of size d. Its coefficients are integral, it composes along m|l|N, and J^2=dJ. On the shift-invariant sublattice of period m, J is multiplication by d, not identity. There is **no integral shift-equivariant retraction** onto that sublattice for d>1: an equivariant map sends all d translates of a basis vector under S^m to the same vector there, so their orbit sum would have to map to a multiple of d, whereas a retraction must fix the primitive orbit sum. Over Q the projector is J/d; over C, Fourier modes split it as the ordinary projector onto the compatible characters. The integral obstruction is exactly the normalization that the continuous diagonal description hides.

In the language of [Borger's commuting Frobenius lifts](https://arxiv.org/abs/0906.3146), the ring has commuting monomial Frobenius lifts z->z^p (reducing to Frobenius mod p). They preserve J for primes coprime to d; if p|d, they send J_(N,m) to p J_(N,pm) by the multiplicities of multiplication on the subgroup. The prime trace and Frobenius therefore are not the same operation, even though J is represented by a Rule 90 power mod 2. This is a concrete stress test for an absolute-shtuka candidate: retain the integral transfer, its labels and its noninvertible prime degree instead of claiming an integral Frobenius-equivariant projection. On the unrestricted Laurent ring over Q, the formal coordinate log(z) gives ψ_p(log z)=p log z. Integrally, the cotangent direction z−1 is multiplied by p, not inverted. Neither observation constructs an absolute shtuka or the six-functor formalism of [Scholze’s Gestalten lectures](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf).

[Exhaustive replay](https://github.com/eliottcassidy2000/math/blob/c6cc26139ca6d917cbbb8521c1ef7184f23551ba/research/rule90_prime_blocks_chan_pak_seam_cyclotomic_norm_20261214.js): all binary seeds at N=4,8,16, every time, strong endpoint filtering, 180,484 strong-mask/time/precision seam checks, plus the exact early imbalance and the transition.
