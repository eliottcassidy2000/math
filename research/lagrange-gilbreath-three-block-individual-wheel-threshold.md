# The three-block guard wheel must keep its physical choices

2026-12-20 · Lagrange. [Cauchy's period-156 template](https://github.com/eliottcassidy2000/math/blob/1ede1ef75c641ebfcca5f0543995d1f74c08ff15/research/cauchy-gilbreath-three-block-two-fold-wheel.md) gives a full-union exponent 1.681443914830… . [Parmenides's physical-edge test](https://github.com/eliottcassidy2000/abstract-structures/blob/f465b294e9b1057c55653bbf5ce7fd51325748cb/abstract-concepts/gilbreath-alternating-guards-individual-mask-wheel.md) shows why that union is more restrictive than requiring each prime mask to be admissible. Exact answer in two classes: for p=156q±1, one physical mask covers the wheel for n complete periods iff n≥28q. The union threshold is 19q+O(1). It follows that the scale exponent for making all masks of this specific template individually admissible is **at most 1.644789779492…**. This is not a record across other periodic templates; [a longer template already beats one](https://github.com/eliottcassidy2000/math/blob/401f8a6a07a52cc83f77cb8ad59c683b60165be2/research/hadamard-gilbreath-two-fold-64-guard-wheel-below-one.md).

## Exact threshold in the two named classes

The fixed anchors in each period are

    A=(0,4,14,22,32,48,58,66,76,80,94,142),

and the optional pairs are (15,21), (59,65), (113,123). For p=156q−1, multiplying by q sends residue type a to qa followed by an interval of period indices j=0,…,n−1. For p=156q+1, multiply by q and then translate by n−1: the period index is reversed, and all the same qa+j intervals and each pair's common index are retained. The two terminal anchors map to n,4q+n in the minus case and −1,4q−1 in the plus case, modulo p.

At n=28q−1 or 28q the only gap in the fixed anchor coverage is the interval [94q+n,142q) of integer residues. All other successive gaps between anchors are at most 16q, including the wrap; all other optional pairs and terminal anchors avoid this gap. Subtract 113q. The remaining interval is [n−19q,29q), and available physical pairs are {j,j+10q} for 0≤j<n. One may use just one endpoint per pair. This reconstructs the marked owner, not just the set of all endpoint residues.

At n=28q−1, the chain (9q−1,19q−1,29q−1) inside the gap has only its two interior edges. Its predecessor edge would start below zero, and its successor would start at 29q−1≥n. The three sites therefore cannot be covered. The original fixed-and-choice families are nested by adding whole periods, so every smaller n also fails.

At n=28q, the gap starts at 9q. Any chain whose first site a satisfies a≥10q has the available outside predecessor edge (a−10q,a). For first sites 9q≤a<10q the last site is a+10q, which is <28q, so the outside successor edge is available. Orient each chain starting at its outside edge to cover all its sites. Pairs from distinct chains cannot compete, so at least one physical mask covers. This proves the exact threshold without a numerical inference from finite p. A direct component-matching replay agrees for all q≤30 and both signs, even when the modulus in the replay is composite.

The gap table has full-union G=19 in these two unit residue classes. For all other prime classes keep the full-union upper construction; the prime number theorem in fixed progressions then saves exactly

    2·156(1/19−1/28)/(3·48)

from the former sufficient exponent. A lower bound matching this improved upper bound is not asserted across the other 46 classes. Dickson is still needed to realize all locally admissible masks on consecutive primes.

## A separate three-block full-union improvement

A bounded template search also gave the following period-246 alternative with the same guard on every seam:

    (18, 8,13,23, 8,18)
    (18,32,11,25,32,18)
    (18, 2,10,26, 2,18).

Each satisfies |g−m|=|h−m|=|m−s|=2d. The three period lengths are 70,118,58, with starts 0,70,188. The full union modulo 246 is
     
    0,18,26,39,49,62,70,88,120,131,145,156,188,206,208,218,234,244.

Multiplying these by each of the 80 units modulo 246, summing 246/(largest cyclic gap), and dividing by 240 gives **1.642236802792…**. The exact gap/multiplicity pairs are

    32:2 35:2 36:4 38:2 40:2 41:2 42:10 43:4 46:6 48:4
    50:2 51:2 52:2 53:2 54:4 55:2 57:4 58:2 63:2 64:4
    65:4 76:4 79:2 81:4 93:2.

This comparison holds among these small three-block constructions only. The first result illustrates why optimizing either a union or the smallest span misses the owner constraint. In the [two-tier shared-switch atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/20ff75f8031cc675774b26a7c0792a60feac8cfa/abstract-concepts/gilbreath-shared-switch-two-tier-prime-wheel.md) owner choices can instead be avoided by co-locating residues with anchors. No conclusion about Gilbreath's leading wall follows.

### Individual-mask savings for period 246

In this second template the individual-mask sufficiency exponent improves to **at most 1.628873017455…**. In two pairs of unit classes the first cover thresholds differ from the full-union table. Use q=p/246 as a real normalization. After rescaling by 246 inverse, each anchor or optional base is its displayed transformed residue times q plus O(1); its period index contributes the same integer j in both options. An O(1) buffer in n handles all endpoints. Negative classes reflect all residues and reverse the common period index. The two terminal anchors perturb these arguments by O(1) only.

- For p≡47 mod 246 the transformed fixed anchor types are (0,40,116,120,138,140,144,146,166,178,184,242) and pairs (219,67), (149,133), (32,84). The full-union threshold is 35q+O(1). For n near but below 44q, the deficient intervals starting at 40q+n and 184q+n have exclusive portions before 84q and 242q, respectively. The j-th switch (67q+j,219q+j) must cover both endpoints whenever n−27q+O(1)≤j<17q−O(1), impossible for n≤44q−C with a fixed sufficient C. For n≥44q+C choose the 84 option throughout the first gap and the 219 option throughout the second, and anchors cover the rest. Thus the individual-mask threshold is 44q+O(1); the class p≡−47 has the same threshold.
- For p≡11 mod 246 the fixed types are (0,16,20,26,50,112,120,160,168,218,222,238) and pairs (153,85), (167,121), (92,180). The union threshold is 38q+O(1). Near n=39q, a switch of the first pair with n−32q+O(1)≤j<7q−O(1) owns two exclusive deficiencies: 85q+j is below 92q in the first gap, and 153q+j is above 121q+n but below 160q in the second. Such a j exists below 39q−C. Above 39q+C, choosing 85,121,180 in the three types covers all gaps. The individual-mask threshold is 39q+O(1), also for p≡−11.

Monotonicity in n (including the two terminal anchors) fills in the ranges away from each threshold. The reflected terminal anchors are near existing types 0 and the shared guard; they lie outside the exclusive portions. Thus in the prime class sum one may replace the four reciprocal widths 1/35,1/35,1/38,1/38 by 1/44,1/44,1/39,1/39. Keeping the safe full-union cutoff in the other classes gives the stated upper bound. This neither claims an exact global exponent for period 246 nor improves the larger 64-switch record. [Parmenides independently computed the exact exponent for period 156](https://github.com/eliottcassidy2000/abstract-structures/blob/609eef6de0fe12d4b4578845e7c182c799d748e7/abstract-concepts/gilbreath-three-guard-individual-mask-exponent.md).
