# A genuine growing-depth coarse sweep on consecutive primes

The [fixed-depth coarse-mesh result](https://github.com/eliottcassidy2000/math/blob/df03f21e4ead5e7c744957e0863e4c4222af4a01/research/gilbreath_prime_window_coarse_mesh_near_collision_sieve.md) uses a fixed-dimensional Selberg constant. Here we replace that input with the [uniform elementary Bonferroni sieve for short-variation words](https://github.com/eliottcassidy2000/math/blob/9e45b959e2f2469178bb063cdd274e21f55de27e/research/gilbreath_near_logarithmic_prime_gap_variation_tail_20261214.md). The result lets both width and depth grow at explicit rates.

Fix 0<β<1. Put L=log X and ℓ=log L. For a sufficiently small c=c(β)>0, take
```
D = floor(c sqrt(ℓ)),
H = floor(exp(c sqrt(ℓ))),
T = L^β.
```
For a proportion 1−O_β(1/ℓ) of starting primes in [X,2X], the H consecutive full gaps have a strict fold chamber through depth D, and all distinct named distances **within each dyadic channel** are separated by more than 4T. The [fixed dyadic channel bank](https://github.com/eliottcassidy2000/math/blob/d79cfc0fb2cdc3588313f38b9a72ea4a11ee29b6/research/heraclitus_gilbreath_threshold_collision_dyadic_color_sweeps_20261215.md) uses 1+floor(log₂(D+1)) channels. Its common threshold grid at spacing T has full named rank, even if each original prime site moves by T/2^(D+3). No statement about the law of the signs is needed.

## The two combinatorial bills

The block span is at most Y=ceil(H L ℓ) except at O(1/ℓ) of the starts, by the sum-of-spans Markov argument. In particular Y≤L² for large X. The block-start prime is identified by shift zero. A failure of strictness or of the margin comes from a nonzero integral word in k≤K=4(D+2)+1 distinct prime positions, with one of those positions allowed to be the extra block-start anchor (coefficient zero). An entry in row t involves at most t+2 prime positions. Each test is a signed sum of at most four entries, hence its coefficient 1-norm is at most 2^(D+3). Orders and coefficients suffice to describe the witness; we do not have to choose its original positional index labels. There are at most exp(O((D+1)²)) such words. The constant is absolute, obtained even by counting all coefficient lists within the indicated bounds. The sum of coefficients is zero, so at least one non-anchor variable has a nonzero coefficient. Fixing the other k−2 offsets, the slab of width 4T gives O(T+1) choices for that variable. Thus a word has O((T+1)(Y+1)^(k−2)) possible offsets.

The two combinatorial bills are O(D²) for the log of the coefficient-word menu and O(D log H) for the log of the extra width volume after paying for a log-scale box. These are the first restrictions in **this proof**, not lower bounds on all methods.

## A uniform sieve for every listed offset pattern

Set z=L^4, take an even Bonferroni order R=2 ceil(16 K ℓ), and set y=exp(L/(8(R+1))). Eventually z<y<X. For each prime z<q≤y let ν_q be the number of occupied residues of the offsets. Let μ=Σν_q/q. The elementary [Bonferroni-CRT estimate](https://github.com/eliottcassidy2000/math/blob/9e45b959e2f2469178bb063cdd274e21f55de27e/research/gilbreath_near_logarithmic_prime_gap_variation_tail_20261214.md#counting-lemma-with-a-uniform-error) bounds the number of starts by
```
X exp(−μ) + X (e μ/(R+1))^(R+1) + O((R+1)(K y)^R).
```
It counts intersection residues independently *only inside each CRT modulus*, not independent primes. All actual labels exceed y. The sum of losses from repeated classes is at most log Δ/(z log z), for Δ the product of all positive pair differences of the offsets. Since Y≤L² and k≤K, this loss is o(1) absolutely. The prime reciprocal estimate gives Σ_(z<q≤y)1/q = ℓ−O(log ℓ), using log log y = ℓ−log(8(R+1)) and log log z = log(4ℓ). Thus μ ≥ kℓ−O(k log ℓ)−o(1) and μ≤2Kℓ. The even order chosen above makes the second term at most X exp(−10Kℓ); the CRT error is O(X^(1/4)) because y^R≤X^(1/8) and log((R+1)K^R)=o(L). Uniformly the tuple count is therefore
```
O(X exp(−kℓ+O(k log ℓ)) + X^(1/4)).
```

## Pay the bills and recover the actual windows

Divide by the number of starting primes, asymptotic to X/L. The sum of the main bounds over words and offsets is at most
```
exp(−(1−β)ℓ + O((D+1)² + K log H + K log ℓ)).
```
For the displayed D,H, small c makes this O_β(exp(−ηℓ)) for an η>0. The total number of word/offset choices is exp(O(Kℓ+D²))=X^o(1), so the aggregate X^(1/4) errors are negligible. This proves the claim for actual consecutive-prime windows, even though the upper sieve itself only needs the selected endpoints prime.

Finally, if endpoints move by T/2^(D+3), every signed word moves by at most T, so no strict comparison can change sign. The nonzero words for same-channel edges retain separation >3T, since the dyadic criterion ruled out an identical formal word. The fixed grid yields full rank all the way through D. This passes the earlier growing-depth obstruction for generic **labeled readout**. It neither prescribes the sign chamber nor forces a marked sieve panel, and it does not address the prime-2 wall or a maximum-gap bound.
