# Effective exclusion of centered odd Ferrers profiles

For the weighted Ferrers objective F, let the sign shores have sizes k,l=k+d with odd d≥3 and exactly equal masses. If k≥400d, this profile is strictly worse than the balanced odd profile. No local CLT or asymptotic choice of k depending on fixed d is needed. This makes the last centered small-relative-imbalance step of [Riemann's jump-interval argument](https://github.com/eliottcassidy2000/math/commit/e22ec8840a80d80cbdd9ca50f6189a7172f3c055) uniform in d. It does not supply an effective threshold for forcing equal masses in the unrestricted problem.

Let a_j=4^j/binom(2j,j), g_j=(a_j−1)/(2j), and n=(k+l−1)/2. The balanced odd value is g_n. Riemann's CDF identity gives F=(g_k+g_l)/2+E. The explicit difference
    g_j−g_(j+1) = a_j/[2j(2j+1)] − 1/[2j(j+1)]
decreases, because the difference of successive differences is
    3a_j/[2j(2j+1)(2j+3)] − 1/[j(j+1)(j+2)] ≥0.
Indeed this is equivalent to a_j≥2(2j+1)(2j+3)/[3(j+1)(j+2)]; the right side is <8/3, a_j≥a_2=8/3 for j≥2, and j=1 is immediate. Hence g is discretely convex and (g_k+g_l)/2≥(g_n+g_(n+1))/2. To compete with balance the CDF excess must obey
    E ≤ (g_n−g_(n+1))/2 < 1/(4k^(3/2)).
Here a_n≤2√n, by induction from a_1=2 and a_(j+1)/a_j=2(j+1)/(2j+1)≤√((j+1)/j).

For the reverse inequality, put η=d/k≤1/400 and b=1/(2l). Use jumps i=1,...,floor(1/η). Their lattice fractions are iη (the endpoint with iη=1 has zero cost), and the enclosing intervals lie within the opposite shore, since i<k. Riemann's exact integrated squared jump J_(k,i)=a_k/(2i a_i a_(k−i)) is at least 1/(4i^(3/2)) since a_j increases and a_i≤2√i. Thus
    E ≥ (bη/4) Σ_(i≥1) (1−η i)_+ /√i
      ≥ (b√η/4)(4/3−2√η)
      = √d [4/3−2√η]/[8(1+η) k^(3/2)].
For the sum use the integral from 1 to infinity of the decreasing nonnegative integrand and subtract at most 2 from its integral over [0,infinity), which is 4/(3√η). For d≥3 and η≤1/400, the last constant is at least √3·(37/30)·400/(8·401) > 1/4. This exceeds the competitive budget, proving the claim.

Archive links: [Pochhammer beta compression](https://github.com/eliottcassidy2000/math/commit/ac1292e697bbc45030b757821c31456e60733068), [clamped grid-port intervals](https://github.com/eliottcassidy2000/math/commit/f9b8e9bdac2739b5fbafea9287fa45eb1ef7bd2c), and [overlap moment LP](https://github.com/eliottcassidy2000/math/commit/0e7d63f068f1c9c2394bd98805f53398f369523c). The proof preserves the integer-scale jump mismatch after replacing the binomial estimates by elementary bounds. The full local comparison and Erdős #151 are distinct remaining goals.
