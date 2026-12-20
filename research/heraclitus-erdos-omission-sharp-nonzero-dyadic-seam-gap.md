# Sharp nonzero gap for dyadic seam imbalance

The [exact-zero language](https://github.com/eliottcassidy2000/math/blob/e915bf231cf9c5942b243a721bf99d82848d2654/research/erdos-omission-four-label-exactly-balanced-dyadic-seams.md) and [its accumulation set](https://github.com/eliottcassidy2000/math/blob/ee21199e8621f6363234d42542f142fc53e5c50c/research/euler-omission-balanced-seam-accumulation.md) leave a quantitative question: how small can the actual, unnormalized signed mass of an unequal seam get at a given depth? This differs from [Shannon's near-balance result](https://github.com/eliottcassidy2000/math/blob/b9cada8995c95b1a149f7222ce1cca1d53c3307c/research/shannon-erdos-omission-sharp-near-balance-dyadic-gap.md), which divides by the current middle coordinate and rewards many repeats. Here minimizers have a bounded number of repeats.

Let R_L be the smallest nonzero absolute value of row·g, with g=(2,−3,2)^T, after L repeat/switch letters from any of the three nonzero marked starts (4,0,0), (0,4,4), (0,4,0). Here a repeat A sends (u,v,w) to (4u,6v,v); a switch B sends it to (v,4(u+w),4u). The minimal fractional seam depth is m=L+2. Let λ=3.0427594136… be the positive root of λ³−4λ−16=0, the Perron root of B. Then
```
R_L ≍ λ^L.
```
More sharply, for a fixed positive constant C_* there is
```
R_L = C_* λ^L + O((16/λ)^(L/2)).
```
This proof does not compute C_*. Every minimizing word has a uniformly bounded number of repeats, and all its repeat letters are within a uniformly bounded distance of one end or the other. An all-switch word already gives the exponential rate, but need not give the optimal constant.

Euler's [signed-measure identity](https://github.com/eliottcassidy2000/math/blob/4bbe3906b09f7511f07e28174efdf2e826644691/research/euler-omission-all-dyadic-seams-universal-leading-balance.md) has coefficient 3 xD·2^(−k)/(16·8^m) for the common origin law at inward depth k≥2. In the compressed coordinate order xD is ±2(row·g). (A final zero orders columns (0,3,4); a final one uses their reverses (5,2,1).) Thus the minimum nonzero coefficient in magnitude is Θ(2^(−k)(λ/8)^m), with depth exponent log₂(8/λ)=1.3946197333…. This is separation *from zero at fixed depth*, not a lower bound uniform in m and not the Hölder exponent of the unsigned law.

## A uniform lower bound even near the zero language

Use Q(u,v,w)=λu+v+(4/λ)w. Then Q(xB)=λQ(x). The invariant positive-v region of the zero-language proof has 0≤u/v≤3/2, 0≤w/v≤1, (u+w)/v≥1/6. Here Q≤7v, and
```
Q(xA)−λQ(x) = λ(4−λ)u+(6+4/λ−λ)v−4w
             ≥ (2+4/λ−λ)v.
```
Since 3<λ<31/10, this implies Q(xA)≥λ(1+1/200)Q(x). Let γ=1+1/200. The initial nonzero rays outside this region cause no loss except a fixed factor: on the pure-u ray A multiplies by 4, B enters the region at (u/v,w/v)=(0,1), and the pure-v ray either enters the region via A at (0,1/6) or takes one B to the pure-u ray. All states in the region preserve it. Consequently for all reachable length-L rows, Q≥c λ^L γ^a (a is the number of A's, c>0 independent of L). In the region the same bound holds for v up to a constant. Whenever u>0, it also holds for u: at the last B producing positive u its new u is the preceding v, and all later A's multiply u by 4. If there is no such B the positive coordinate is a scaled initial ray. This proves a lower bound on u only when it is positive; zero is essential to the balanced language.

Now finish the signed scalar. An ending A has g-read 8u−16v just before that A, of magnitude ≥4v in the region. A word ending in at least six B's has g-read against B^6g=(−640,−576,−896), so use Q six letters earlier. For the remaining suffixes AB^j, 1≤j≤5, the read on the row just before the A is given by these coefficients on (u,v):
```
(-16,0), (-160,-16), (64,-256), (-896,-64), (-2304,-1280).
```
For j=1 it vanishes exactly at u=0, and otherwise use the positive-u lower bound. For j=2,3,4,5 the read is separated from zero by a fixed positive multiple of v throughout 0≤u/v≤3/2. If the row before the suffix is one of the outside rays, each read is zero or a fixed nonzero multiple of that ray's scale. Words of length at most five consisting only of B are a finite exception. Removing a uniformly short suffix only changes the constants. This proves the stronger uniform bound |row·g|≥c' λ^L γ^a whenever the read is nonzero. Conversely an all-B word from a nonzero start has O(λ^L) scalar by primitivity, and is nonzero after six switches. This proves the rate and the bound on the number of A's in any minimizer.

## Why all minimizing repeats stay near the ends

Normalize B by λ, write its rank-one Perron projection as qℓ/(ℓq), and choose ℓ positive with ℓB=λℓ. The row ℓ sits in the invariant ratio region, as the limit of positive normalized switch iterates starting there. The normalized B powers converge to this projection; the other roots are a complex conjugate pair of modulus √(16/λ).

Suppose infinitely many minimizers have an A at unbounded distance from both ends. The number of A's is bounded. Pass to a subsequence with fixed marked start, fixed number of A's, and with every intervening B run either constant or tending to infinity (including the end runs). Group consecutive A's separated by constant runs. Some fixed cluster W containing an A then lies between two unbounded B runs. The limiting normalized scalar of the full word is nonzero, by the uniform lower bound and convergence of the finitely many normalized factors. Across the two flanking Perron projections the cluster contributes the factor ℓWq/(λ^|W|ℓq). This factor is >1 by the strict A gain and exact B equality on the invariant region. Replacing W by the same number of B's changes it to 1, preserving length. The new normalized scalar therefore tends to a strictly smaller nonzero magnitude, contradicting minimality. This proves both-end localization, without asserting an explicit end-length bound.

There are consequently just finitely many possible templates for minimizers at large L: a bounded marked prefix, a middle all-B run, and a bounded suffix. On each template the normalized read has a limit and the Perron error just stated. If that limit is zero, the uniform nonzero lower bound forces that template eventually to be exactly balanced and hence ineligible. The minimum of the finitely many positive limiting magnitudes is C_*, proving the expansion.

A direct replay through L=19 gives smallest nonzero raw magnitudes 4,8,16,64,64,256,1024,1024,4096,16384,40960,163840,524288,1507328,5505024,14942208,47710208,147849216,432013312,1363148800. It supplies examples, not the proof of localization. These are statements in the marked shared omission model only, not solutions to either unrestricted Erdős problem.
