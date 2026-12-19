# Exact multiplicity of Rule 150's last-born words

Use the [four-chart birth recurrence](https://github.com/eliottcassidy2000/math/blob/99c14b33379c6342c0f2dfd5415157099d3d5ef2/research/hadamard-rule150-sharp-all-width-horizontal-word-cutoff.md), not just its last time. For dyadic M≥4 and width M<n≤2M, the number of words first seen on the last birth row is

    M−1             n=M+1
    3               n=M+2
    2(n−M−2)        M+3≤n≤2M.

At radius r≥2, put M=2^ceil(log₂ r) and n=2r+1. If r is a power of two, use the next dyadic interval for n and there are 2r−1 last-born words. Otherwise the count is 2(2r−M−1). It is exactly the number of remaining free truth-table entries **that the very next final update fixes**, not the total number of unexposed entries. Hence the class of surviving rules shrinks by a factor two raised to this count at the sharp deadline.

## Proof by differencing the overlap census

Let A(n,t) be the number first seen at row t. At a positive odd row 2v+1, the even charts are unchanged from the preceding row; the two odd charts add A(floor(n/2)+1,v)+A(ceil(n/2)+1,v). Subtract the number of new double exposures of the three periodic templates; the five fixed overlap corrections cancel for these rows when n≥6. Write b=floor(n/2)+1 and c=ceil(n/2)+1. The published phase clocks give both the birth in either chart and the time of double exposure (the larger of the two parent clocks).

Carry an auxiliary assertion: at width M+2, row 3M/2−1 contributes M words, before the last row. The base M=4 follows from the direct counts (widths 5,6,7,8 give final multiplicities 3,3,2,4; at width 6, row 5 gives 4).

For width M+1, the parent lengths are M/2+1 and M/2+2, giving M/2−1 and M/2 at parent time 3M/4−1. No template is double-exposed there, since the longer parent's template clocks all lie later. At width M+2, both parent lengths are M/2+2, giving twice M/2 at the earlier row with no template overlap. At its final row the parents each contribute 3 and all 3 become double-exposed, leaving 3.

At n≥M+3 the final parent time is 3M/2−1. A parent length x between M/2+2 and M contributes 2(x−M/2−2), with zero at the lower endpoint. A parent at M+1 contributes M−1 instead of the extrapolated M−2: one extra. It also creates one additional double exposure since its unique expensive template hits the clock now, while the other chart already exposes that rotation. If both parents have length M+1 the expensive rotations occur at two distinct child phases, so the correction is two, not one. This exactly cancels the extras, leaving 2(b+c−M−4)=2(n−M−2).

Direct orbit enumeration reproduced the formula through width 65. This is a moving spatial comparison for the Rule 150 impulse, not a stationary Rule 30 theorem.