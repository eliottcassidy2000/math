# Signed Hall difference entropy improves the one-probe constant

Let c=ζ(3)/ζ(2), and let S(H) be the fewest vertices of a fixed connected tree probe whose one exact saving determines every external Hall profile with shores at most H. The [profile entropy](https://github.com/eliottcassidy2000/math/blob/889b25b855ba991e94746d58a12fcdb0e7b4ef12/research/erdos600_hall_profile_exact_entropy_constant_20261214.md) gives a lower coefficient and the [original random probe](https://github.com/eliottcassidy2000/math/blob/6db02c11254d5538571f21f4d3feb2710b9095cc/research/erdos600_hall_tomography_one_tree_probe_sharp_scale_20261214.md) gives an upper coefficient twice as large. Counting actual differences instead of ordered pairs improves the bound:
```
3 c^(1/3) ≤ liminf log S(H)/H^(2/3)
          ≤ limsup log S(H)/H^(2/3) ≤ 3(7c)^(1/3).
```
The new upper coefficient divided by the lower one is 7^(1/3), strictly below 2. The exact leading log-size constant remains open.

## The difference set has exact entropy

A profile is a nonnegative multiplicity vector on primitive positive pairs. A difference m of two profiles has its positive and negative parts each separately within both shore budgets H. Conversely every such signed vector is a difference (use its positive and negative parts themselves). Even if the empty profile is disallowed, the leading asymptotic below is unchanged, since its lower bound uses positive near-full budgets for both signs.

Tilt a signed vector by exp(-t times its absolute total shore size). At a primitive pair of sum a+b, write q=exp(-t(a+b)); a nonzero multiplicity has one sign or the other, not both. The per-pair factor is
```
1 + 2q/(1-q) = (1-q²)/(1-q)².
```
Hence Z_diff(t)=Z(t)²/Z(2t), with Z the unsigned partition function. In particular log Z_diff(t)~(7/4)c/t². If D(H) is the number of actual signed differences, each allowed vector has absolute total shore size at most 4H, so
```
log D(H) ≤ 4Ht + log Z_diff(t).
```
Set t³=7c/(8H), giving the upper asymptotic coefficient 3(7c)^(1/3).

For equality, the unsigned mean coordinate sum is (c+o(1))/t³ by the marked primitive-pair estimate in the entropy proof. The signed total absolute sum in either coordinate has mean twice this minus twice the unsigned mean at 2t, by logarithmically differentiating the corresponding two-coordinate partition function Z_diff(t_A,t_B)=Z(t_A,t_B)²/Z(2t_A,2t_B). Each sign receives half by symmetry. Thus each of the four marked sums has mean ((7/8)c+o(1))/t³. Its variance is O(t^(-4)): at each pair the second moment of the positive part (or of the negative part) is bounded by that of an unsigned geometric multiplicity, since the signed normalization is at least the unsigned one. Summing the squared coordinate weights against those second moments gives O(t^(-4)) just as for the unsigned geometric second moment. Here the identity sum_(k≥1) k² q^k multiplied by (1-q) is q(1+q)/(1-q)², bounded by twice the standard geometric variance.

Take t³=7c/[8(1−epsilon)H]. With probability tending to one all four marked sums lie between (1−2epsilon)H and H; the individual standard deviations are o(H). Each such vector has tilted mass at most exp(-4(1−2epsilon)Ht)/Z_diff(t). Taking epsilon to zero after the limit proves
```
log D(H) ~ 3(7c)^(1/3) H^(2/3).
```

## Use one obstruction per signed difference

The finite rational bank from the [probe decoder](https://github.com/eliottcassidy2000/math/blob/113b963e4ecd3b5a780ae880078ffa5a473c6f25/research/erdos600_hall_profiles_star_probe_tomography_20261214.md) detects every nonzero difference. Choose each bank multiplier uniformly and independently in [1,D(H)+1]. Each signed difference fails with probability at most 1/[D(H)+1], because a single bank coordinate on which it reads nonzero determines at most one bad value of the corresponding multiplier. One union bound over *differences* provides a separating vector. Realize its multiplied blocks as one tree using the ordered Hall construction. The vertices cost at most a polynomial factor times D(H)+1. The lower coefficient is still the basic output count. The exact difference entropy is the price of this union-bound argument, not a lower bound on optimal tree probes or a proof of Erdős #600.
