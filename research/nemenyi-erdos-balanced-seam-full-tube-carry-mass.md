# The entire balanced-seam tube under the four-label carry law

Let S be the closure of the nonempty balanced dyadic seams for the marked four-label omission law on [0,2], and let μ be that carry law. Then as h increases,
```
μ{dist(x,S) <= 2^(-h)} = (1183/4374) h (3/4)^h + O((3/4)^h).
```
Moreover, the normalized restriction of μ to the full tube converges weakly to the same 6:6:1 weighted ladder law as the single-depth statistic. This concerns the **whole tube**, not a sum of windows allowed to overlap or a cutoff at shallow centers.

[Weil's geometric tube](https://github.com/eliottcassidy2000/math/blob/15e00597e1d1791d4ff6f0878eb634f33d12c6c9/research/weil-erdos-balanced-seam-double-accumulation-tube-law.md) and [Lagrange's exact grid formula](https://github.com/eliottcassidy2000/math/blob/28caa73e73581ac99b1d0389943b8bce6c58a960/research/lagrange-erdos-balanced-seam-exact-tube-and-grid-law.md) count geometric volume: their normalized mass goes half to 0 and half to 3/2. Under the carry law those endpoints receive no limiting mass. Keeping the measure is essential, just as retaining the readout on an [across-fold seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) is distinct from knowing its address.

## 1. Keep the disjoint shallow windows

Set δ=2^(-h). All distinct seams of minimal depth m<=h−2 are at distance at least 4δ. The [pooled absolute-zoom calculation](https://github.com/eliottcassidy2000/math/blob/4a46f482d1f4f2889d7f7bcdd8879f2776bd82f4/research/hadamard-erdos-balanced-seam-pooled-absolute-zoom-law.md) gives their total mass as (1183/4374)h(3/4)^h+O((3/4)^h), excluding the integer seam. In detail, each m contributes a concentrated profile of strength (91/1458)(3/4)^h times the sum of relative weights on its rung. The weights come from the [two geometric ladders](https://github.com/eliottcassidy2000/math/blob/a854ee9469bc29a9672efcb267e9a3843f5fa3f4/research/nemenyi-omission-balanced-dyadic-seam-weight-spectrum.md), whose summed rung weight is 13/3+O((2/3)^m). The origin corrections total only O((3/4)^h) by summing their relative factors proportional to (2/3)^(h-m). Since all but O(1) shallow-rung weight tends to that same limit per unit rung, Cesàro averaging of the fixed-depth weighted limits gives the weak limit for the shallow tube. Replacing a point in a window by its center costs at most δ in location.

## 2. Bound the entire deep remainder, without summing its windows

The [exact seam coordinates](https://github.com/eliottcassidy2000/math/blob/ee21199e8621f6363234d42542f142fc53e5c50c/research/euler-omission-balanced-seam-accumulation.md) put each seam of minimal depth m near an anchor:
```
anchor: 1, 2^(-ell) (ell>=1), or 3/2-2^(-ell) (ell>=2)
distance: 3*2^(-m).
```
So the radius-δ tube of every seam with m>=h−1, plus all accumulation points, is contained in tubes of radius 7δ around these anchors and the two endpoints 0 and 3/2. Bound 7δ by 8δ. At an anchor of minimal depth ell, its common-prefix carry row has norm O(4^ell), uniformly over the ladders. On the left its common prefix is all zero from integer mark zero. On the right, from integer mark one, the common prefix starts with zero and then has ell−2 ones: after the first one its compressed row is on the pure-u ray, where repeat multiplies by 4. The first right anchor, with ell=2, is covered by increasing the constant. Both oriented child rows also have norm O(4^ell), since each child uses one fixed matrix.

For ell<=h−5 the inward zoom formula at absolute depth h−3 (at least two levels beyond ell) now gives
```
μ(B(anchor,8δ)) <= C (4/8)^ell (3/4)^(h-3-ell)
                <= C' (3/4)^h (2/3)^ell.
```
The total of these bounds converges geometrically. Anchors with ell>h−5 are within 16δ of 0 or 3/2, so all their 8δ neighborhoods fit in two fixed-multiple-δ endpoint neighborhoods. Each has mass O((3/4)^h) by the fixed dyadic profile formula. The anchor at 1 has that bound as well. Thus the entire remaining tube has mass O((3/4)^h). Its mass vanishes relative to the shallow tube, proving both assertions.

The weak limit has 6/13 at 1, 6/13 on the left ladder and 1/13 on the right, with successive weights in each ladder in ratio 2/3. The coefficient of h is an actual carry measure of a union. We do not claim a second-term constant or a bound for either unrestricted Erdős problem.

## Finite replay

On the grid of depth M=h+14, merge radius-δ intervals around all seam centers through M; this is a lower enclosure. For an upper enclosure add radius-(δ+2·2^(-M)) windows around all anchors through M and 0, 1, 3/2. Every deeper seam is within (3/2)·2^(-M) of its anchor; if the anchor is deeper than M, the coordinate formula instead places it within 2·2^(-M) of an endpoint. For the union mass, subtract exact carry CDFs at the component endpoints. At a dyadic cut, each binary 1 contributes the mass of the cylinder obtained by replacing that bit with 0 and stopping there. Use denominator 4·8^M throughout. Seven shallow sums at h=6,10,16,24,32,48,64 agreed exactly with their pooled matrix formula. At h=64 the full normalized mass in units of (3/4)^h lies between 19.6742 and 19.6791, while the shallow-only value is about 15.6600.
