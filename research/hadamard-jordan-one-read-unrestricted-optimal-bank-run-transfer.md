# The one-read rung: exact finite-state series for unrestricted Jordan partitions and their optimal banks

The prior colored-partition formulas counted pairs (partition, optimal fixed bank) requiring b>=2 distinct reads from every primitive witness interval. The remaining b=1 rung allows repeated parts and all single-rank susceptibilities, so it cannot be obtained by specializing the hard-core series at two colors. Combine [Weil's disjoint primitive interval rule](https://github.com/eliottcassidy2000/math/blob/99c4146838e1f95ef1bc7e778d51b72cf8c7a63e/research/weil-jordan-disjoint-primitive-certificate-factorization.md) with [our colored-bank series](https://github.com/eliottcassidy2000/math/blob/8eb098afc4e9b376503362e8522b8503ec0d3707/research/hadamard-jordan-optimal-robust-bank-colored-partition-bijection.md).

**Theorem.** The bivariate series Z_1(q,y) = sum over all Jordan partitions lambda of q^|lambda| y^C(lambda) times the number of optimal one-read banks is given by an exact finite-state run transfer. Its state count is constant even though arbitrary gaps and multiplicities are permitted.

## Run weights

Group occupied positive sizes into maximal consecutive runs [s,t]. Each occupied size k may have multiplicity exactly one, weight q^k, or >=2, weight q^(2k)/(1-q^k). A repeat yields one singleton primitive rank; if k is internal to a run of length>=3 then it is a singleton even without repetition. With virtual size zero, size1 is a forced singleton if its run has length>=2. A gap between occupied runs of sizes e and s>=e+2 gives one contraction interval [e+1,s-1], width s-e-1 (this includes the singleton at gap2). These intervals are independent from the run weights. For an initial occupied size s>=2, the virtual-zero connector contributes y(s-1), while initial size1 contributes 1.

Write

    E_k=q^k + y*q^(2k)/(1-q^k),
    I_k=y*q^k/(1-q^k),
    E'_s=I_s if s=1, otherwise E_s.

Here E is a free endpoint weight and I is a forced singleton weight. A one-site run has R(s,s)=E_s. A two-site run has
    R(s,s+1)=I_1 E_2                    if s=1,
             E_s E_(s+1)+(2y-1)q^(2s+1) if s>=2.
The correction replaces the both-single case (weight q^(2s+1)) by its width-two spread, which chooses one of two ranks and contributes 2y. If at least one endpoint repeats, the spread contains its singleton and is not primitive. If s=1, virtual zero makes the first endpoint vulnerable so the spread is never primitive.

Longer runs have R(s,t)=E'_s E_t product_{k=s+1}^{t-1} I_k: every interior position is already a singleton; no adjacent spread is primitive. This accounts for all primitive intervals exactly once. There is no trailing contraction because no occupied block lies to the right of the last run.

## Transfer and constant-size state

Let G_t be the total series of nonempty partitions whose last occupied size equals t. Let C_s encode all earlier runs and the connector to a new run at s:

    C_1=1,
    C_s=y[(s-1)+sum_{e<=s-2}(s-e-1)G_e]  (s>=2).

Then
    G_t=sum_{s<=t} C_s R(s,t),     Z_1=1+sum_{t>=1} G_t.

Only constant many formal-power-series registers are required:
    P_t=sum_{e<=t-2}G_e,  W_t=sum_{e<=t-2}e G_e,
    C_t=y[(t-1)+(t-1)P_t-W_t] for t>=2.
Update P and W by G_(t-2) at each step. For long runs introduce
    H_t=sum_{s<=t-2} C_s E'_s product_{k=s+1}^{t-1} I_k,
    H_2=0,
    H_(t+1)=I_t(H_t+C_(t-1)E'_(t-1)).

So G_1=E_1, and for t>=2,
    G_t=C_t E_t + C_(t-1)R(t-1,t) + E_t H_t.

Together with the running output sum and two previous needed G values, this is a fixed-size linear recurrence over the formal series ring, with q,t,y-dependent coefficients. One pass across sizes 1,...,N gives every coefficient through mass N; arbitrary unseen multiplicity is carried by the geometric series, and arbitrary unseen gap is carried by its count and first moment P,W. No partition listing needed. This finite transfer is an exact starting point for an asymptotic analysis of the unrestricted one-read rung. It is not legitimate to reuse the b>=3 independent-color saddle or b=2 hard-core continuant without this changed transfer.

## Replay

Independent direct enumeration of all partitions through mass 36, at y=1,2,3,4, gave 396,532 partition-evaluations and 148 total-coefficient comparisons. For every partition built all elementary spread/contract intervals, removed every strict superset, and multiplied their literal widths and y^d. The finite transfer agreed exactly in BigInt arithmetic at every mass and y. This validates repeated lengths, occupied triangles, virtual zero, and long contraction gaps.

## Three fresh archive mechanisms

- [Guarded-run transfer for every domino budget at inverse length three](https://github.com/eliottcassidy2000/math/commit/21964e9f65e934e0053202b7d65796ebf4c98143) inspires replacing arbitrary run histories by the few endpoint classes. Here the transfer is exact over formal series.
- [July character-chain exact t-level decomposition](https://github.com/eliottcassidy2000/math/commit/24781e13b770f1e5882eb218e0c39d54f36b9710) suggests retaining the true run boundary rather than relying on aggregate occupancies.
- [March Mobius/block identity global not levelwise](https://github.com/eliottcassidy2000/math/commit/d03644f1e4e94a74e8519c738df178b439fe4667) warns against importing a count identity without its actual block condition. The exceptional run starting at1 shows why the virtual-zero boundary must be kept separately.

This completes an exact generating transfer for b=1, complementing Cauchy's b=2 coefficient asymptotic and the b>=3 colored laws. It is a count of actual marked one-read certificate banks, not a universal unknown-partition decision-tree law or A000568 itself.
