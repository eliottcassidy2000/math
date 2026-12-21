# Odd dilation can remove the digit gap in marked Gilbreath fibers

The [first four-bit cap 22](riemann-gilbreath-four-marks-first-four-bit-cap22.md), [five-bit cap 56](lagrange-gilbreath-five-boundary-marks-sharp-five-at-cap56.md), and [five-bit cap 112](hardy-gilbreath-five-marked-boundary-five-adaptive-bits.md) are genuine lower bounds at their given physical scales. They are not invariant under rescaling: even multiplication by a small odd integer can change which digit queries exist. This is an arithmetic distinction within the exact marked observer, not a change to its possible histories.

Absolute differences are homogeneous. Scaling the cap, every prescribed mark, and every reported integer driver by the same positive integer D sends the *entire* next-driver fiber A to D A, exactly. Thus a power of two merely renames bit positions, but odd multipliers need not preserve the optimal decision tree. Here are three full fibers; digits are counted from the lowest bit at 0, and the signature lists each three-bit result as a decimal integer in the given candidate order.

| Original next-driver fiber | Original adaptive depth | Odd D | Three fixed digit positions | Scaled signatures |
|---|---:|---:|---|---|
| (1,3,5,9,11,17) | 4 | 3 | 1,3,4 | 4,2,6,7,0,5 |
| (1,3,5,9,17,33) | 5 | 5 | 3,4,5 | 0,4,6,5,2,1 |
| (0,2,4,16,40,64) | 5 | 5 | 3,4,6 | 0,4,2,3,5,1 |

The known original witnesses establish the original lower bounds, and all scaled signatures are distinct. Three is optimal because there are six possible outputs. The new caps are 66, 280 and 560 for these scaled witnesses. This shows that the number of queries can change even though scaling gives a bijection of entire integer tapes.

## Exact finite reduction for any fiber

For a finite A of nonnegative integers, define the phase test at real θ∈[0,1) by
```
P_θ(x) = floor(2xθ) mod 2,    x∈A.
```
There are finitely many distinct phase masks: partition [0,1) at j/(2x) for positive x∈A and integers j, and keep one point per open interval. Exact boundary masks are realized immediately to the right as well. The least adaptive (or fixed) digit budget **over all positive odd dilations** is precisely the least budget using this finite phase alphabet.

One direction is immediate: bit k of Dx is the phase at θ=(D mod 2^(k+1))/2^(k+1). For the other direction, take the finite phases used by any decision tree or fixed bank, choosing interior representatives of their masks. For each phase choose a closed dyadic interval of some common width 2^(−w) contained in the corresponding open interval. Its w-bit address prescribes the highest w bits of the fractional phase. Place those addresses in separate w-bit blocks of one integer D, in any order above a reserved odd low bit. Reading at the highest bit of a prescribed block realizes its chosen phase mask: lower blocks only fill the remaining fractional digits inside the same dyadic interval, and higher blocks do not affect that bit. This compiles all nodes of the tree simultaneously, not a different dilation on different branches. No assumption is made that the phase alphabet always attains the information-theoretic minimum.

Moreover every achievable budget is attained for a density-one subset of odd multipliers. Take the finite block of digits from any one construction, with sufficiently many guard bits underneath to preserve its finite set of masks independently of lower outside digits. Each disjoint occurrence of that fixed word in a multiplier gives the same tests translated in bit position. In uniformly sampled odd L-bit numbers there are floor((L−2)/w') disjoint interior trials of probability 2^(−w') for a word of width w', because those bits are independent; avoiding the word has exponentially small probability in L. Thus exceptional multipliers have a power saving by size.

For the cap-22 fiber, a concrete sufficient word is 0001100000 (most significant bit first). At offset s, let floor(D/2^s)≡3 mod 32 and require the five bits immediately below s to be zero. Then the discarded fractional part is less than 1/32, so multiplying by any x≤17 cannot create a carry into bit s. The three tested positions s+1,s+3,s+4 give exactly the first-line signatures. A direct scan of the 2,048 odd multipliers up to 4,095 found 2,014 with adaptive cost three and 34 with cost four. The density proof does not assert an exact classification of those exceptional multipliers.

This makes the digit lower bounds physical-scale statements. It does not make artificial dilation an available measurement of genuine prime gaps, or supply the integer caps on the prime wall.
