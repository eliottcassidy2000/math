# Vanishing tilt improves the actual least-miss density exponent

The [tilted-head ballot bound](https://github.com/eliottcassidy2000/math/commit/da2101adae02f1be17225db9ea9e8693836bf5a9) for s=1/16 yields exponent .024292... for the possible density of a nonempty invariant set with least element b. The exponent for heads tends to η=1−H₂(log_3 2)=.0500444728... as s decreases. The missing step is a per-label strict-arrival count with fully tracked constants as s→0. The estimate below obtains the exact limiting exponent with only a polylogarithmic cost.

**Result.** Let B be nonempty and forward invariant under the positive shortcut map, with b=min B. For every ζ>0,
```
   limsup_(X→∞) # (B ∩ [1,X])/X
       <= C_ζ b^(−η) (log(2b))^(1/2+ζ).
```
In fact the same bound holds at each finite X after changing the constant. No convergence of the *variable-tilt* landing law is needed. For the conjectural miss set, this tightens the upper scale conditional on a least miss b; it does not force zero density or rule out b.

## Strict rows with a small tilt

Use [Plasma's first-arrivals residue argument and renewal strip bound](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/first_arrivals_uniform.tex#L415-L610) as inputs. In particular the short-prefix residue-comparison lemma used there is unchanged; we need it only for modulus 3 with any fixed polynomial saving P. The renewal strip bound for the fair binomial walk is independent of the tilt. The following records the changes in the strict-row proof, rather than assuming that its s=1/16 constants are uniform.

Take 0<s<=1/16, θ=log₂3, p=(1−s)/θ, and M_s=1/[3(2^s−1)]=O(1/s). A strict arrival at y means every site b' steps before the landing is >2^(s b') y. Assume y>=M_s, so the product correction on a strict path is at least exp(−M_s/y)>=e^−1. Strict rows D_l(h) count length l/count h arrivals with weight λ=3^h2^−l, over the entire offset support [0,M_s]. At a fixed count h the affine offset lattice has spacing λ; thus D_l(h)<=M_s+1, and the whole row has mass <=(l+1)(M_s+1).

Here is the improvement in the **first failed suffix test**. If the first failure is at b' steps from the target, the preceding backward site (b'−1 steps from the target) is >=2^(s(b'−1))y, including b'=1 where it is y. Its positive predecessor at the failure site is at least one third as large: this is immediate on the even branch, and (2u−1)/3>=u/3 for u>=1 on the odd branch. Hence the logarithmic product correction up to and including the failure is <= M_s/y + C/y, an absolute bound for y>=M_s. Since the failed site is <=2^(s b')y, the odd count k_(b') on that suffix is >= p b'−C_0 for an absolute C_0. The fixed-tilt argument used M_s in this step rather than M_s/y, which would be too expensive when shrinking s.

For a row of length l set t=floor(s l/16). Retain only the height tests on the last l−t steps, then compare the removed first t steps in residue classes by the source short-prefix mixing lemma. The candidate starting interval has size O(M_s/λ+1) and the retained conditions are tests of the state and odd count at time t, exactly as in the source. The residue-comparison error before restoring tests is
```
        O_P( M_s t^−P + λ 2^(2t) )
```
for p_mod=3 (and trivial residue modulus 1), once t exceeds a constant depending on P. For the restore step, a first failure at b'>l−t forces >=p v−C_0 odds among v>t positions of the first 2t parity bits, by subtracting the still valid count inequality at l−2t, as in Plasma. The gap between p and 1/2 is uniformly positive for s<=1/16. Parity bijection on the odd-modulus progression and the binomial tail therefore charge O(M_s exp(−c t)+λ2^(2t)); the incomplete block of residues is included in the second term. This holds for l sufficiently large that t exceeds constants, with no dependence on y.

Prepend the last headward test as in the source: a zero halves the row weight, and a one multiplies by 3/2 on exactly the preceding starts in one mod-3 class. Because the rows include the whole offset range, no comparison of shifted offset cutoffs is needed after applying the residue estimate. On all contributing count rows h<=p(l−1)+1, so λ<=3·2^−(sl) and λ2^(2t)<=3·2^(−7sl/8). Thus the (ell^1) error between D_l and the fair one-step convolution of D_(l−1) is bounded by
```
        O_P( (l+1) [ s^−1(sl)^−P + 2^(−csl) ] ).
```
The possible new failure at b'=l is covered by the same restoration count. This comparison requires only the source's modulus-3 input, not the full backward asymptotic or tight interval estimate.

## Uniform cutoff cost

Fix P>2 and take u=P/(P−1), L0=ceil(C_P s^−u), with C_P large enough for the residue comparison above. For early rows l<L0 and a strip of unit width in the log scale w(l,h)=l−θh, each l contributes at most one h since θ>1. Thus their combined strip mass is O(L0/s). For later rows start the convolution recurrence at L0: its initial row has mass O(L0/s), and the accumulated absolute errors are
```
   O_P(s^(−P−1) L0^(2−P)+s^−2)
    = O_P(s^(−2−1/(P−1))).
```
The source's uniform fair-renewal strip bound applies to each shifted convolution separately, so the total strip mass over all l has this same bound. A weighted start in a strip contributes weight 2^−w. Since x=2^w y d_y and d_y>=e^−1, only w<=log₂(X/y)+log₂ e is possible for x<=X. Removing weights and summing the lower strips geometrically gives
```
   # {strict-s arrivals to y with start <=X}
         <= C_P s^(−2−1/(P−1)) X/y,      y>=M_s.
```
This proves the needed small-tilt estimate without a new limiting distribution.

## Optimize against a least element

For each x, the earliest minimizer of 2^(st)T^t x exists, since T^t x>=1. Its landing y is an s-head and the preceding segment is a strict arrival. For x in B the landing y is in B, hence y>=b. Our ballot count is uniform over 0<s<=1/16: p varies in a fixed compact interval above 1/2, hence the binomial-geometric and convolution constants may be kept uniform. Dyadic summation of 1/y over heads >=b gives
```
   C_P s^(−2−1/(P−1)) b^(−(1−H₂(p))) / (log(2b))^(3/2).
```
For large b set s=1/log₂(2b), so b>=M_s. Smoothness of H₂ here gives 1−H₂(p)=η−O(s), and b^O(s) is bounded. The resulting log exponent is 1/2+1/(P−1). Choose P large enough to fit any ζ>0. Small b are covered by increasing the constant. This is an exponent improvement, not a uniform claim about the limit s=0 where an earliest tilted minimum is no longer guaranteed by exponential growth.

## Corpus crosswalk

- [Pinned Smith bulk versus endpoint repair](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_smith_full_residue_bulk_and_endpoint_independence_20261210.md): uniformity in the pinned register matters for moving a parameter with the observation scale. The fixed s proof alone likewise cannot be sent to s=0.
- [Marked-line valuation probe distribution](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_habiro_valuation_probe_cost_distribution_20261210.md): a cost distribution can improve on a crude uniform ceiling. Here short rows use at most one count per unit log strip, rather than charging the entire count row in every strip.
- [Near-logarithmic Smith run tomography](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_smith_warm_run_finite_rank_tomography_20261210.md): a finite-family bound can survive a moving scale only when one tracks the scale dependence of the readout. Our loss is explicit in s and is optimized against b, not hidden in a fixed-parameter constant.
- [Source landing labels](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p01_one_random_start/landing_law_and_densities.tex#L1-L137) fix the tilt at 1/16; the modified tilt is used here only for a counting upper bound. Heraclitus's endpoint-entropy analysis and the ballot log gain supply the head count, separately from the variable strict-arrival budget.
