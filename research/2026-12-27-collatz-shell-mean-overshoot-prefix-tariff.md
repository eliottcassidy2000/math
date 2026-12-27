# Charge only the overshoot's extra drift: local-limit shell occupation law

2026-12-27. For arbitrary selected returning states in a positive nonrepeating shortcut Collatz orbit, one can retain the square-root exact-layer gain and use the *mean* overshoot at a much smaller tariff than the full word entropy. There is no bounded maximum gap assumption.

## Result

Let W>=2 and A>=cW for fixed c>0. Select N distinct orbit visits x_i in [A,A+W]. For each select a later visit to the same shell at its own lag j_i>=L=ceil(log_2(W+1)), not necessarily the first such return. Put e_i=j_i-L>=0, and ebar=N^(-1)sum e_i. Then
```
 N <= C W^H / sqrt(log W) * 2^[(B+O(log L/L)) ebar],
 H=H2(alpha)=0.949955527188..., alpha=log 2/log 3,
 B=(1-alpha) log_2(alpha/(1-alpha))=0.285506819734....
```
If all the selected full return words avoid 111 (overlapping triples of consecutive odd steps), then
```
 N <= C W^h / sqrt(log W) * 2^[(B0+O(log L/L)) ebar],
 h=0.35919399558..., B0=(2/3-alpha)log_2 Z=0.22622857...,
 t=3.9371846..., Z=t+t^2+t^3=80.47057...,
 P(J=j)=t^j/Z, j=1,2,3, E J=1/(1-alpha).
```
Constants are uniform in the orbit and the selected bank, given c (and the fixed code). In particular bounded mean overshoot retains the entire sqrt(log W) improvement; ebar=O(L/log L) retains it up to a bounded factor after pricing 2^(B ebar). If every overshoot is <=L, the O(log L/L) tariff error can be removed altogether. These are not claims about the existence of suitably returning visits.

The previous full-return code charged H ebar (or h ebar) and had no local-limit gain at varying lengths. The improvement is to count the **already distinguished L-bit prefixes**, charging only the maximum extra odd drift of the added suffix, not its complete entropy.

## 1. Endpoint receipt and a nonuniform excursion cost

Use the [two-ended shell receipt](https://github.com/eliottcassidy2000/each-problem/commit/43fa9306945641905c273ecaf00313d85f4b4a2c). For completeness U=x+1 has exact odd multiplier 3/2 and even update (U+1)/2, so for a segment of j ticks between two shell states:
```
 (s-alpha j) log 3 = log(U_j/U_0)-E_j,
 0<=E_j=sum_even log(1+1/U_l)
      <= C min(gamma^j/(A+1), log(j+1)),
 gamma=exp(log 2 * log(3/2)/log 3).
```
The geometric bound follows from U_l >= (A+1) max(2^(-l),(3/2)^(-(j-l))) and summing the minimum of its reciprocal branches. The logarithmic bound follows from distinctness and positivity: U_l are distinct integers at least 2, making sum 1/U_l no larger than the harmonic sum through j+1. The log endpoint ratio is bounded below by -log(1+W/(A+1)), uniformly O(1) since A>=cW.

For j=L+e with e<=L, gamma^j/(A+1)<=C(gamma^2/2)^L=O(1), and in fact exponentially small as gamma^2<2. If e>L, then log(L+e+1)<= C (e/L)log(L+1) (the ratio log(L+e+1)/e decreases for e>=L). Thus with s_i the number of odd updates in the entire j_i word,
```
 s_i >= alpha(L+e_i)-C-C(e_i/L)log(L+1).
```
There is no worst-excursion or worst-overshoot hypothesis. The correction is paid only by the actual overshoot, and is uniformly bounded when e_i<=L.

## 2. Read just the fixed-length prefixes

Let h_i be the odd count in the first L bits. These L-bit words are distinct since the starting shell has width W<2^L and equality of shortcut parity prefixes is equivalent to congruence modulo 2^L. The suffix can have at most e_i odd steps, so
```
 h_i >= alpha L-(1-alpha)e_i-C-C(e_i/L)log(L+1).
```
For a no-111 word the suffix, even without knowing its starting run, has at most (2/3)e_i+2/3 ones, giving
```
 h_i >= alpha L-(2/3-alpha)e_i-C-C(e_i/L)log(L+1).
```
The key is that the suffix has been used only to constrain the odd count of an injected prefix. This replaces the full-return coding cost by a one-dimensional count deficit.

## 3. Mean-cost layer bound

For unrestricted length-L binary words with h ones, Stirling or the binomial maximal atom bound under Bernoulli(alpha) gives
```
 count(h) <= C 2^(H L)/sqrt(L) * w^(-(h-alpha L)),
 w=alpha/(1-alpha)>1.
```
For no-111 words the exact renewal layer estimate is similarly C 2^(h* L)/sqrt(L) Z^(-(h-alpha L)); see [the renewal local-limit proof](https://github.com/eliottcassidy2000/each-problem/commit/f2b7bf1bbc77745ce1220af10324f0bd0b947e98). In brief, write the word as its zero-terminated blocks 0,10,110 and a terminal run of length 0,1,2. Tilt lengths with probabilities t^j/Z. For a fixed zero count z>= (L-2)/3, the local atom of the length sum is O(z^-1/2) by its three consecutive positive probabilities. Removing the tilt gives the asserted geometric factor.

Suppose a set of distinct allowed words has average odd count >=alpha L-D, with D>=0 arbitrary. The total score
```
 sum_selected (1+h-alpha L+D)_+
```
is at least N. Summing this same score over *all* count layers (including only h-alpha L+D>-1) and applying either local-limit bound gives C 2^(H L)/sqrt(L) w^D: the residual geometric sum over h-alpha L+D>-1 is uniformly bounded in its fractional phase. This is valid even when D grows with L. In the no-111 case replace H,w by h*,Z.

Use D=(1-alpha)ebar+C+C ebar log(L+1)/L, or D=(2/3-alpha)ebar+C+C ebar log(L+1)/L. Since 2^L=Theta(W), the stated bounds follow. The method preserves the sqrt(log W) factor without requiring identical lengths or uniform factor density. If every e_i<=L, use the bounded excursion cost in Section 1 and drop the error term in the tariff.

## 4. Consequence for occupying a positive fraction of a shell

If N>=epsilon W for fixed epsilon>0, for these chosen returning partners the mean excess lag must obey
```
 ebar >= [(1-H)/B] L - O(log L)
      = 0.1752829332... L - O(log L)
```
or, when all full return words avoid 111,
```
 ebar >= [(1-h*)/B0] L - O(log L)
      = 2.83255998... L - O(log L).
```
Derive this by taking binary logs in the bound and isolating ebar; the denominator B+O(log L/L) differs from B by only O(log L/L). It is a physical obstruction to densely occupying a thin shell **with short mean returning partners**. The no-111 lower bound is larger than the range over which every intermediate-height geometric error alone is bounded, so the joint harmonic/geometric cost estimate matters.

The result does not constrain arbitrary selected visits without a later same-shell partner. Nor does it show that any divergent trajectory enters a shell with positive-density visits. The short-lag translate and pair-count bounds concern a different selection mechanism and remain complementary.

## 5. Independent deterministic replay of the score bound

The combinatorial layer envelope was checked against exact binary and no-111 count rows (recurrence by length, odd count and terminal run) through length 64 (2,144 layers per code; maximum scaled layer factors 0.823456 and 26.289166); the inequalities in Sections 1–4 are analytical. Numeric constants use the positive length tilt, not an inferred random model. The bound is a deterministic statement about actual injective Collatz prefix banks.

Archive connections: [mixed real/arithmetic gate guard](https://github.com/eliottcassidy2000/math/commit/f91e6da00d43e1c092a6aba4720f42f716f38afc) uses complementary constraints instead of trying to solve an entire longer word; [mean-cost record logarithmic gain](https://github.com/eliottcassidy2000/each-problem/commit/f2b7bf1bbc77745ce1220af10324f0bd0b947e98) supplies the local-limit layers; [phase cost frontier](https://github.com/eliottcassidy2000/each-problem/commit/c09c796b01fd2a8b94797da741a3be076b2bf436) tracks the sharper constant of the fixed-mean layer law. The new feature is that varying return lengths are reduced to a single named prefix length rather than treated as extra free symbols.
