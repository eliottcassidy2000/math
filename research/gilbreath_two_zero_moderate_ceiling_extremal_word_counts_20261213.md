# Two zero endpoints under a moderate driver ceiling: every span and exact extremal counts

The [one-mark clipped clock](https://github.com/eliottcassidy2000/math/commit/f45602d8cf3c818f6d88768c2bd8c7551b9925f3), [two-mark linear regime](https://github.com/eliottcassidy2000/math/blob/cf55bcdbcfcc40f11712b741e9f8749cd209e4e9/research/hadamard_gilbreath_two_zero_clipped_linear_clock_20261213.md), and Shannon's concurrent moderate-ceiling maxima motivate the calculation. Here require both endpoints of [0,L] to finish at zero, every final height to be ≤H, and every driver to be ≤D. This is an abstract fold word, not something supplied by a prime row.

Assume H<D≤2H and let t≥2. The maximum span is (t−2)D+2H when t is even, and (t−1)D when t is odd. Every shorter nonnegative real span is achievable. For integral H,D,drivers every even span through that maximum is achievable (odd spans are impossible). Put k=D−H (a positive integer). For t=2m and t=2m+1 respectively the **numbers of extremal integer words** are

    even: 2 binom(k+m−1,m−1) − 1;
    odd:  floor(k/2) + 2[binom(H+m,m) − binom(k+m−1,m)].

## Maxima and the no-gap construction

For any word, L≤S=Σ c_i because the right endpoint can fall by at most c_i each tick. Returning the left endpoint 0 to zero supplies a signed partition of the drivers into equal totals. When t is odd the smaller part has at most (t−1)/2 letters, giving the upper bound immediately. When t=2m, only L≥(t−2)D+2H need be considered for an equal or larger span; this length is at least (t−1)D. The right endpoint must subtract at every tick before the last (its remaining height before tick j≤t−1 is at least (t−j)D). The last tick also subtracts because it ends at zero. Thus L=S. The whole intermediate interval contains zero: each driver lies between 0 and its current right-marked height, so the fold creases the interval at that driver. In particular c_t≤H. If the two signed classes have different sizes, their sum is ≤(t−2)D; otherwise the class containing c_t has total at most (m−1)D+H. This gives the even bound.

More generally, when L=S for any nonnegative word, all intermediate intervals contain zero for the same reason. Their maxima follow U_i=max(c_i,U_(i−1)−c_i); unrolling gives the exact cap test

    c_i ≤ H + Σ_{j>i} c_j    for every i.                        (*)

At the even maximum use (H,D,…,D,H), with an even number of middle Ds. At the odd maximum use (D−H,D,…,D,H), with an odd number of Ds. Both return the left mark to zero and pass (*). Real shorter spans follow by scaling the entire construction.

For integers t=2m, use word (h,d₁,d₁,…,d_(m−1),d_(m−1),h) with 1≤h≤H and h≤d_i≤min(D,2h). The left mark stays h after every double fold, and (*) holds with cap h. Half-spans fill each interval [mh,h+(m−1)min(D,2h)]. For consecutive h the intervals touch or overlap on the integer line: in the unclipped branch (2m−1)h≥m(h+1)−1, and in the clipped branch (m−1)D+h≥m(h+1)−1 because D≥h+1. This covers half-spans from m through H+(m−1)D. Smaller ones use pairs of unit folds and zero padding. For t=2m+1 use (d−H,d,d₁,d₁,…,d_(m−1),d_(m−1),H) with d,d_i∈[H,D]. The first two folds take the left mark to H and pairs preserve it. Thus half-spans mH through mD are covered; smaller ones follow from the even 2m result with ceiling H and an extra zero. The argument for that subcase is simply selecting m identical pairs with independently chosen amplitudes ≤H. Integral parity requires L even since both output marks are zero.

## Count the extremal words by a marked deficit process

At either maximum L=S: in the odd case the partition upper bound already applies to S. Write e_i=D−c_i. Their total is 2k for t even and D for t odd. Both are ≤D. At each pair, the left mark enters with height no greater than the sum of prior deficits. Hence the first letter of the pair lies at or above that entrance, and the pair updates

    x → |x+e_(2j−1)−e_(2j)|.

This increases by at most e_(2j−1)+e_(2j). Equality permits an odd-slot deficit alone at any point, or an even-slot deficit alone when the incoming x is zero. Consequently a sequence of pairs attaining **all** their available deficit must have all deficits in the odd slots, except possibly one even slot, which must be the first nonzero deficit.

For t even, the partition proof forces c_t=H, so e_t=k. To return to zero at the last pair, the left height before that pair must equal k−e_(t−1), exactly the sum of defects in all preceding pairs. Thus those preceding pairs must saturate at every step, with the final odd-slot deficit allowed freely. All such words pass (*) because the suffix contains H. No earlier even deficit gives binom(k+m−1,m−1) allocations among the m odd slots. For an earlier even deficit at pair j<m, put a positive amount there and share the rest among m−j later odd slots. The hockey-stick identity gives the same count minus one when summing these cases. This yields the even formula.

For t odd, let S_0=c_t. Because e_t=D−S_0, the sum of defects in the prior m pairs is S_0. The last fold returns to zero iff the prior pairs saturate. If S_0≥k, (*) is automatic; there are 2 binom(S_0+m−1,m−1) allocations (odd-only or with a first positive even-slot defect, now including that last pair). If S_0<k, (*) at the penultimate letter requires e_(t−1)≥k−S_0>0. Saturation then forces it to be the first nonzero defect: it carries all S_0. This is possible exactly for ceil(k/2)≤S_0<k, giving one allocation at each such S_0. Its earlier suffix sums are already at least D, so no other cap test binds. Summing both regimes produces the odd formula. When D=H, the same count with the zero-deficit case handled separately is the earlier 2 binom(H+m,m)−1 law.

## Exact checks

Enumerating all words for H=1,…,5, H≤D≤2H, and t=2,…,5 gives 80 matching maximum/count pairs. With H=2,D=3,t=4 the span is 10 and exactly three words attain it. With H=4,D=7,t=5 the span is 28 and exactly 19 words attain it. For a single even shelf rather than the whole real interval, one may apply this spectrum with effective cap K=2 floor(H/2)+1 as long as K<D≤2K: 1-Lipschitz interpolation gives necessity, and the integer outputs on that shelf are even and round the cap K down to H.
