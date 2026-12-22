# Sharp all-lag energy ceiling for any eventually two-adjacent-digit decimal expansion

Dec 22, 2026. Extends [the adjacent-lag defect tariff](https://github.com/eliottcassidy2000/math/commit/29fc886297a0355734ea8f3c464a9a96612c2865) and complements the [single-lag gap](https://github.com/eliottcassidy2000/math/commit/b6cfa75a789ef9bd8fcff650f6b5d46451d3f0f7) and [Fourier moment obstruction](https://github.com/eliottcassidy2000/math/commit/01970c571e10c6bcb15b8b0858c7e286660266c6).

**Theorem.** Fix any positive integer lag l. If x has an eventual decimal tail over two consecutive digits, then

    limsup_(N->infty) (1/N) sum_(n=1)^N ||(10^(n+l)-10^n)x||²
      <= E_l = (1/81) [1 - (40/(99l)) (10^l-1)/(10^l+1)].

This is sharp at EVERY lag: repeat a block of l copies of the lower digit and l copies of the upper. Thus E_1=1/121, E_2=1/101, and E_l increases to the trivial pointwise square width 1/81. For pi, a strict violation at any one fixed lag would rule out not only {6,7} but every eventual adjacent alphabet. No such pi-specific estimate is established.

## Reduce to a constrained spin chain

Write b_i in {0,1} for the tail after subtracting its lower constant digit. Let rho=1/10, z_i=b_i-b_(i+l) in {-1,0,1}. The actual signed fractional-tail difference is sum_(j>=1) rho^j z_(n+j). Its magnitude is at most 1/9, so the circular norm loses no information. For a periodic sequence of period N, averaging and expanding the square gives exactly

    E = H/(99N),
    H = sum_i z_i² + 2 sum_(k>=1) rho^k sum_i z_i z_(i+k),

indices cyclic. Every run of +1 or -1 in z has length at most l: sites at separation l cannot have the same nonzero sign, by the definition of z.

The following stronger relaxation suffices: among ALL periodic ternary sequences z with runs of nonzero constant sign of length at most l, H/N is maximized by alternating complete l-blocks +^l -^l (allowing periods divisible by 2l). For an arbitrary periodic length the same value is an upper bound. For l=1, the adjacent-lag theorem already proves the desired claim on actual binary sequences; work below with l>=2.

### Remove every zero while increasing H

Assume N>2l+2. If a zero may be filled by either sign without violating the run cap, fill it. The square sum gains one; for every lag k the cyclic product sum changes by at most two (two incidences), and the total possible loss in the second term is at most 4rho/(1-rho)=4/9<1. Thus H rises.

If neither filling is legal, this is necessarily an isolated zero between opposite-sign runs each of length exactly l. Fill by the left sign, and flip the last site of the old left run. Since l>=2 this preserves the run cap (the new opposite-sign singleton and the new left-sign singleton are separated). The square sum again gains one. At lag 1 the product sum loses exactly four: the old three affected contacts have sum 1, and the new ones all equal -1. At every k>=2 the product sum changes by at most six, by performing the fill and flip successively. Hence the total loss is at most

    8rho+12rho²/(1-rho) = 14/15 <1.

This edit increases H by at least 1/15. Repeat until there are no zeros. All edits are in the relaxation; their intermediate strings need not come from a binary b. This is legitimate for an upper bound because the original z satisfies the relaxation and the final extremizer DOES come from a binary b. In fact the argument also gives an energy deficit of at least (# zero sites)/(1485 N) below the relaxed maximum.

### Complete runs are best in the sign-only relaxation

For a cyclic sign string of length N with m runs r_i<=l, put f=m/N and epsilon=f-1/l>=0. The fraction p_k of positions with different signs k sites apart determines H/N=1+2 sum_(k>=1) rho^k(1-2p_k). In the perfect l-block string p*_k=k/l for 1<=k<=l and has the usual triangular period 2l thereafter.

At k=1, p_1-p*_1=epsilon. For k<=l, count crossed walls in each forward k-step window. Their mean count is kf. The loss when replacing count by parity is at most twice the number of consecutive wall pairs contained in the window. A pair separated by r_i contributes precisely (k-r_i)_+ windows. Therefore

    p_k >= kf - (2/N) sum_i (k-r_i)_+
        >= k/l + epsilon [k - 2l(k-1)/(l-1)].

The last inequality uses (k-r)_+ <= (k-1)(l-r)/(l-1) for 1<=r<=l and sum_i(l-r_i)=lN epsilon. In particular p_k-p*_k>=-4(k-1)epsilon for 2<=k<=l.

For k>l use a separate long-lag estimate. Insert copies of the run signs to pad each run to length l. There are s=lN epsilon insertions and the resulting cyclic length N+s is exactly the reference l-block string. For fixed lag k, one insertion changes the unnormalized mismatch count by at most k+1: at most k old start positions have their forward k-step window cross the insertion, and there is one new start. This also holds for k>=current cyclic length by the trivial count bound. Consequently
    p_k >= p*_k - (k+1)l epsilon >= p*_k - (k²-1)epsilon,  k>l.

Sum with geometric weights, using both ranges and weakening the negative tails to infinite sums:
    sum_(k>=1) rho^k (p_k-p*_k)
       >= epsilon [rho - 4sum_(k>=2)(k-1)rho^k
                           - sum_(k>=3)(k²-1)rho^k]
       = (2977/72900) epsilon >0 if epsilon>0.

All terms are exact rationals, from differentiating geometric series at rho=1/10. Hence the full l-block string uniquely maximizes among sign-only periodic words up to cyclic shift, sign reversal, and repeated copies, and bounds every permitted ternary word by the preceding zero elimination. For arbitrary nonperiodic b, cyclically periodize a length-N digit window; away from its last l+K sites the first K summands agree exactly with the original, and error in the remaining geometric tail is O(rho^K). Comparison of means costs O((l+K)/N+rho^K). Let N tend to infinity with K growing slowly. A finite initial prefix also has no effect. This proves the theorem without stationarity or a probabilistic assumption.

## Closed value and actual attainment

For an l-block z, if r sites including the next site remain until its next wall, its smoothed difference equals, up to the block sign,

    (1/9)(1 - 2rho^r/(1+rho^l)),  r=1,...,l.

Each r has frequency 1/l. Squaring and summing the two geometric series yields
    E_l=(1/81)[1-4rho/(l(1-rho²)) * (1-rho^l)/(1+rho^l)],
which is the stated formula. The actual digit blocks b=0^l 1^l generate precisely the sign optimizer. Periodicity of the example is no claim about pi.

Independent checks over all binary cycles of lengths 2l through min(15,3l+3) for l=1,...,5 gave maxima
[[1,0.008264462809917359,0.008264462809917356,[2,1]],[2,0.009900990099009903,0.009900990099009901,[4,3]],[3,0.010686283413556144,0.01068628341355614,[12,455]],[4,0.011098890110988904,0.0110988901109889,[8,15]],[5,0.011348068337498445,0.011348068337498443,[10,31]]]
(columns lag, observed maximum, exact formula evaluated numerically, one attaining [period,bitmask]). This is a sanity check of the all-period argument, not its basis.

## Archive routes

* [March Walsh-Ising tournament Hamiltonian comparison](https://github.com/eliottcassidy2000/math/commit/8e98e51178618a8efa4541d5655a5cd53ae16135): the present geometric convolution square really is a finite-spin pair Hamiltonian. Its hard run cap permits an exact local zero-elimination proof, without assuming the old tournament ground-state analogy.
* [October Collatz compiler uniform switches at -1](https://github.com/eliottcassidy2000/math/commit/674d847518e5d2b54be1b993230cbf80b618df6d): a run-length invariant is only useful if the exact reset/switch at its boundary is checked. Here the saturated opposite-sign run case needs a two-site switch, not independent filling.
* [June–July lonely-runner gap-sum/layer-cake proposal](https://github.com/eliottcassidy2000/math/commit/d17a63ddc0d61295cc82defbe3bc5af8fff38549): the relevant transferable device is weighting cumulative gap counts before integrating/summing. Here short two-wall windows and large-lag insertion errors are separately priced and the exact geometric sum certifies their dominance. The old Farey proposal is not being used as a theorem.
