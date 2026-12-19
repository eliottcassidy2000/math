# Two filtered Rule 30 rows recover generic input at every fixed stride

Extend [Euler's one-step reconstruction](https://github.com/eliottcassidy2000/math/blob/29b8107ef0306bab1e1d9d9ddd6413b17e0b3e49/research/rule30-one-step-two-filtered-rows-generic-reconstruction.md) by using the [opposite-edge derivative](https://github.com/eliottcassidy2000/math/blob/ee1c060f9814985d75ce5950fc91ade9e3af0065/research/rule30-every-nontrivial-finite-xor-filter-fails-at-every-stride.md). For every fixed time t≥2 and every finite XOR filter P of normalized degree d≥1, the pair (Px,PF^t x) recovers an iid fair input almost surely. From only N consecutive sites of the second row, the survival probability of any alternative is at most
    (2^d−1)(1−2^(−t))^floor(N/(2d+2t+1)).
This is an unconditional probability over the random initial row, not a bound for each fixed observed first row. The first row itself is supplied in full.

## A collision test with explicit probability

A fixed alternative is x+k with 0≠k in ker P, and there are 2^d−1 choices. For the discrepancy E_i=(P(F^t(x)⊕F^t(x+k)))_i, differentiate in the initial bits at i+d−t+1 and i+d+t. The latter coordinate intersects only the leading tap of P. The existing mixed derivative identity gives
    D_(i+d−t+1) D_(i+d+t) E_i = K_t(x)_(i+d) ⊕ K_t(x+k)_(i+d).
The variable K_t for output j is the product of t−1 open gates along the maximal-speed left-moving path. More explicitly it is one iff F^s(x)_(j+t−1−s)=0 for every s=0,…,t−2. This follows by chaining the unique rightmost influence edge at each step; its local derivative is 1⊕C. These t−1 gate bits are jointly independent fair bits: their left edges j+t−1−2s are all distinct, so freeze other inputs and back-substitute the leftmost marked variables from right to left using left permutivity. This works for x+k as well, as that row also has fair independent bits.

If k_(i+d+t−1)=1 then K_t(x) and K_t(x+k) cannot both be one, because their first gate requires complementary values of that bit. Thus the mixed derivative is one with probability 2·2^(−(t−1))=2^(2−t). None of the gates depends on either differentiated input (their left edges lie strictly to the right of the first input, and their right edges strictly to the left of the second). Freeze all other inputs. When the mixed derivative is one the 2×2 Boolean table of E_i has odd parity, hence at least one of the four equally likely input pairs gives discrepancy one. Overall
    Pr(E_i≠0) ≥ 2^(−t)
at every site with the named bit of k equal to one.

The output E_i uses only x on [i−t,i+d+t], of width D=d+2t+1. A nonzero kernel row has a one in every interval of d sites. Choose one eligible i in the first d positions of each length-(D+d) block of the N observed sites. Chosen i are separated by at least D, so the discrepancy tests use disjoint inputs, independently for this fixed k. Multiply, then use the finite union bound over k. At t=1 use Euler's sharper exact affine check.

## Deterministic complement repair for finite disturbances

For the filter 1+S, x and its complement are the only alternatives. If x is a finitely supported row, the discrepancy after one step is x⊕Sx, finite and zero only if x=0. The two uniform background states coalesce after one step, so this discrepancy stays finite. Any nonzero finite row difference stays nonzero through Rule 30: at the cell just right of the rightmost difference only the left input differs, and it is permutive. Filtering by 1+S cannot kill a nonzero finite difference. Consequently at **every** t≥1 the only collision with a finitely supported row is the zero row versus its global complement; in particular the nonzero single black seed and its complement are distinguished by the two *full* filtered rows. This does not give their stationary center from a finite front stencil, and does not resolve any [Rule 30 prize](https://rule30prize.org/).

Archive routes: [prefix orientation and lost seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [one named guard per critical move](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), [finite versus permanent memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). The repair uses a second time row, not a universal evolution law for the first.
