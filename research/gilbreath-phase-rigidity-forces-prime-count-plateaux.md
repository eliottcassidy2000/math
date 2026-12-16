# Endpoint rigidity forces plateaux in ordinary short prime counts

The [upper-endpoint identity](https://github.com/eliottcassidy2000/math/blob/207743046984f6bf79d15ea55189ac1068c0dc10/research/gilbreath-first-moment-upper-endpoint-rigidity.md) says the conditional first-moment endpoint 12 can only be attained by synchronized short-band weights. Here that condition becomes a direct test on **ordinary prime counts**, with no harmonic weights in the test. We also obtain an unconditional one-sided density bound for the phase ratio, using the available prime count results at polynomial rather than logarithmic lengths.

## 1. Every intermediate prime count must be the same two-point read at saturation

Assume RH. Write ell=log X, keep the previous normalized medium-band weight B, and put M_X=ell E|Z|/log ell. At any fixed a with 1<a<2 define
```
H=floor(ell^a),  C_H(L)=(ell/H)[pi(L+H)−pi(L)].
```
On any subsequence attaining M_X→12,
```
||C_H(L)−4·1_(B(L)>2)||_2 -> 0 .
```
The **same** set of starting addresses furnishes the atom 4 at every finite list of such exponents, and its density is 1/4. In particular the normalized count collapses to 0 on three quarters of those addresses at each intermediate scale. By contrast if H/ell²→infinity and H≤X/10, RH gives C_H→1 in L². Thus saturation would require near-binary prime density that persists through all fixed subquadratic logarithmic scales but disappears above the square-log clock.

There is a quantitative refutation criterion. Put Delta_X=(12−M_X)_+. Choose 1<b<a<c<2. Then
```
||dist(C_(floor(ell^a)),{0,4})||_2
 ≤ (1 + 1/sqrt(b−1) + 2/sqrt(2−c)) sqrt(Delta_X) + o(1).
```
Any positive lower bound on the left at one intermediate scale improves the upper endpoint. For instance, it is enough that normalized prime counts stay inside [epsilon,4−epsilon] on a positive density of starts. There is no need to establish the full short-interval PNT there.

**Proof.** Use the same kernel a_s=log((s+1)/(s−3)) after s≥6. For this medium-band calculation define it at *all integer* offsets and sample all integer starts temporarily. On odd starts the odd offsets never contribute. Translating any normalized band with lower cutoff at least ell by at most seven changes it uniformly by O(1/log ell), by summing the absolute kernel differences including the two endpoints. Thus outcomes and L² bounds on the mod-8 phase transfer to the all-starts average, and back. The negligible boundary of each sampled interval does not affect these arguments: the maximum normalized count is O(ell), and all shifts used in the short-band proof are polylogarithmic.

Let B_lo and B_hi be the kernels on [ell,ell^b] and [ell^c,ell²], separately normalized to mean one. In the endpoint identity partition the full logarithmic band into low, middle, high. Their weights are b−1,c−b,2−c up to o(1). Each has second moment at most 4+o(1) by the [same weighted two-prime sieve](https://github.com/eliottcassidy2000/math/blob/96dbe2ec84bace832e2155c6f14514b3ea0c7ef9/research/gilbreath-affine-phase-first-moment-short-band-tail.md), and each mean is 1+o(1). Weighted variance decomposition gives
```
||dist(B,{0,4})||_2² ≤ Delta_X+o(1),
sum_bands (logarithmic weight)·||B_band−B||_2² ≤ Delta_X+o(1).
```
The total kernel weight is asymptotic to a fixed multiple of log ell on each band.

For 0≤h≤H, translating the high-band kernel changes its unnormalized coefficient vector by l¹ norm O(h/ell^c) and maximum coefficient O(ell^−c). The diagonal and off-diagonal prime bounds give for any coefficient vector v of polylogarithmic support
```
||ell sum_s v_s 1_(L+s prime)||_2²
 << ell sum_s |v_s|² + (log ell)(sum_s |v_s|)^2.
```
Use the PNT for the diagonal and the upper sieve with Gamma(s−t)≪log ell off the diagonal. Signs cause no problem by taking absolute values. Applied to the translated high kernel after division by its total weight, this is o(1) uniformly in h≤H, since c>a. Hence translating B by such an h costs at most 2 sqrt(Delta_X/(2−c))+o(1) in L², by using B_hi at both ends.

Average B_lo(L+h) over 0≤h<H. Interchange the kernel with the moving average: it now averages normalized length-H counts with starting offsets of size at most ell^b. Shifting one length-H count by s≤ell^b changes only two end strips of total length at most 2ell^b+2. Applying the same prime bound to those strips shows its mean-square change is
```
O( (ell·ell^b + (log ell) ell^(2b)) / H² ) = o(1).
```
Thus the averaged low-band read differs from C_H(L) by o(1) in L². The low-band difference from B costs sqrt(Delta_X/(b−1))+o(1), and the shift bound accounts for the remaining difference to B(L). Finally distance to {0,4} is 1-Lipschitz. This proves the quantitative test and the common-atom limit. For H/ell²→infinity the standard RH Selberg variance gives C_H→1 in L², with the deterministic log conversion negligible.

## 2. Unconditionally the normalized ratio is bounded above in density

Let R(L) be the fixed-normalization affine phase ratio, Z=log R+4. There is an absolute eta>0 such that
```
E[(log R + 10/3 + eta)_+] -> 0,
limsup E|Z| ≤ 4/3−2 eta.
```
The mean here is over the same mod-8 phase. This is not full unconditional concentration, nor does it contradict the RH rare-jump law.

To see this, use the [harmonic representation](https://github.com/eliottcassidy2000/math/blob/7fbab88e5f10bce8aa37982acfe46108b167d59f/research/gilbreath-affine-phase-ratio-conditional-concentration.md), which is unconditional up to the point where RH is invoked: log R=−4W+error, with the error o(1) in L¹ and W=sum_(s≥1)1_(L+s prime) L/[s(L+s)]. By Tonelli the contribution of counts N_L(u)=pi(L+u)−pi(L) has kernel 1/u²−1/(L+u)², which is nonnegative.

For u in [X^beta,X] with beta>1/6 fixed, the q=1 case of [Koukoulopoulos, Theorem 1.2](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf) supplies the short-interval asymptotic in mean, uniformly at these lengths. Passing to integer starts costs O(log X) in the weighted count per endpoint, negligible here, and restricting to the mod-8 phase costs only a constant in the error. Partial summation, or directly integrating the nonnegative kernel, gives contribution 1−beta+o(1) in L¹. The curvature kernel 1/(L+u)² costs O(1/log X).

For X^(1/10)≤u≤X^beta, the q=1 case of [Theorem 1.3 of the same paper](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf), with a fixed epsilon less than 1/30, gives N_L(u)≥kappa u/log X for all but O(X/log^A X) starts, uniformly at each length, with a fixed 0<kappa≤1. The missed positive contribution averaged over both y and length is o(1) by Tonelli; simultaneous pointwise goodness for every length is not needed. This supplies at least kappa(beta−1/10) up to an L¹-negative error tending to zero. Take beta=1/6+kappa/60. Then W is at least 5/6+kappa/20 up to another such error, so eta=kappa/10 is valid in the stated claim. Finally E Z→0 unconditionally by the [phase mean expansion](https://github.com/eliottcassidy2000/math/blob/7959fee206dc9b6bb0530dd506fee7922565b56d/research/gilbreath-phase-mean-inverse-log-cancellation.md); use E|Z|=2 E Z_+−E Z. Neither interval input says enough by itself about polylogarithmic offsets to prove the desired unconditional density limit.

Archive transfer: the [two named parents in Hofstadter Q](https://github.com/eliottcassidy2000/math/blob/7fbab88e5f10bce8aa37982acfe46108b167d59f/05-knowledge/results/euler_erdos422_hofstadter_q_two_rail_slow_window_obstruction_20261212.md) motivate testing synchronized addresses, [Mazur's integral overlap defect](https://github.com/eliottcassidy2000/math/blob/7fbab88e5f10bce8aa37982acfe46108b167d59f/05-knowledge/results/absolute_mazur_joint_defect_petersen_20261209/README.md) motivates switching to an actual readable quantity, and [the losing pentad's local encoder](https://github.com/eliottcassidy2000/math/blob/7fbab88e5f10bce8aa37982acfe46108b167d59f/05-knowledge/results/nim39_fraction_dynamics_20261210/PENTAD-COST.md) keeps translated windows distinct from their coarse support.
