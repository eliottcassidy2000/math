# Exact affine repair classes with one short gap

**PROVED.** Fix an even positive difference Δ between the long and short gaps, a length L, and any nonempty set of permitted short-gap positions, for example those visible in the last-hot Pascal row. To minimize the span under unscaled common shifts it suffices to use the most balanced permitted position. The admissible values of the shifted long gap z are exact CRT classes from the rule below. This is the one-short-gap counterpart of the [sixteen-gap affine-span census](https://github.com/eliottcassidy2000/math/blob/566b41d1eff281a007aadcdbdaa27c8dea0893dd/research/euler-gilbreath-minimum-unscaled-affine-span-432.md) and complements the [variable-palette primorial price](https://github.com/eliottcassidy2000/math/blob/36e5ab34fc9950eaa5045f6455e9b9029b6d30f0/research/hardy-gilbreath-dyadic-sharp-primorial-price.md). The raw difference width is fixed here.

Let w be the minimized value of max(i+1,L−i) over the permitted positions. Require z even and z>Δ; the extreme gaps are z−Δ and z. If the whole three-gap alphabet is to be even, additionally require 4∣Δ; the midpoint is then z−Δ/2. For each odd prime p≤L+1:
1. If p≤w or p∣Δ, require z≡0 mod p.
2. If p=L+1 and p∤Δ, allow all classes, including z≡Δ (the short step is zero and repeats an offset).
3. Otherwise allow z≡0, and for z nonzero allow exactly those classes satisfying
       2 ≤ (1−Δ/z mod p) ≤ 2p−L−1,
   reading the representative in {0,…,p−1}.

Indeed the [two-arc criterion](https://github.com/eliottcassidy2000/math/blob/f48453c9b556fcd965d4141b2e8e33475f1ba2b7/research/erdos-gilbreath-one-short-gap-minimal-full-wheel-scale.md) immediately forces the first rule for p≤w. For p>w and z≠0 the bad circular interval for the ratio of short to long step is [p−L,1] mod p. If p∣Δ that ratio is 1, so a nonzero z always fails. For p≤L invert z and apply the complement of the circular interval: since 2p>L+1, it is the stated ordinary integer interval. Prime 2 is handled by evenness and larger primes have too many classes to be filled. As shuffling the short gap toward the center can only shrink the set of bad primes for every fixed z, any z feasible somewhere also works at the balanced choice. The span is Lz−Δ, strictly increasing in z.

There are exactly 1 allowed classes for each forced prime, 2p−L−1 for an optional odd prime p≤L, and p for an optional prime p=L+1. CRT multiplies these local counts for the exact density among even z. If a repair must preserve a specified wheel rule, intersect the relevant local sets with its congruences before combining. A least nonnegative additive repair is the first permitted z at least the original long gap; there is no need to search other short-gap locations. This counts permissible *shift parameters*, not primes or actual gap occurrences.

## Seven-wheel example preserving the original two wheels

For A=2, B=54, Δ=52 and L=7, the hot positions are 2 and 4 and w=5. Without preserving the opposing wheel, the first feasible long gap is 60, with short gap 8 and span 368. Retaining both original wheel rules instead requires z≡0 mod 3 and A′≡−z mod 7, together with evenness; hence z=54+42k, k≥0. Divisibility by 5 forces k≡3 mod 5; the other wheels then pass. Thus the first such unscaled repair is **+126**, giving {128,154,180} and span **1208**. The least dilation is ×5, giving span **1630**. These are sharp minima within the stated shift or dilation classes and do not assert an actual prime run.

## Span-penalty consequence

The balanced placement also weakly maximizes the whole singular series at every fixed dilation. Hence it can be chosen optimally for every positive exponent α in weight/span^α. Relative to the least repair scale of this placement, an extra previously unused prime p improves the objective exactly when

    (p−1)/(p−ν_p) > p^α,

where ν_p is the occupied-class count before introducing that prime. Equality allows either choice; extra prime powers never help for α>0. The choices are independent, and only finitely many are helpful for fixed α because ν_p≤L+1. Thus a most-balanced position *need never switch* as α varies, in contrast to the reported [multi-short-gap phase change](https://github.com/eliottcassidy2000/math/blob/83e299f1a709cee4ebe4fa90637ec7de9fde46bc/research/heraclitus-gilbreath-wheel-lift-span-penalty-exact-phase-diagram.md). This compares singular-series scores. It does not claim prime frequencies.
