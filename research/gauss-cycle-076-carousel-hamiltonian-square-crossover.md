# Cycle 076 — sharp Hamiltonian giant-carousel crossover at m² log2

Manifest 000076 title only from pinned archive; no operational material. Pure tournament enumeration extending 075's path-cover coefficients. Roots: [Stirling forest deficit ratio](https://github.com/eliottcassidy2000/math/commit/1f9b0037522b56bb6d725ec87885535198da6093), [root-two Collatz narrow-rail constant](https://github.com/eliottcassidy2000/math/commit/feca12fbe1ad643e60cfb466c911104589f61fed), [Hamiltonian radix-growth algebra](https://github.com/eliottcassidy2000/math/commit/ba8d0d22ef3f443a451ec01114738f244407d7fd). This is an exact asymptotic phase transition for an explicit tournament family, not an eventual odd-count coverage claim.

Take giant child G transitive of size N. Then F_r(G)=r! S(N,r) (ordered partition into r nonempty paths, each uniquely sorted). In a carousel of outer size2m+1 with all other children singletons,
 H_m(N)=sum_{r<=m+1} c_(m,r) r! S(N,r).
Exact small m: H_1=2^N+1, H_2=2*3^N+7*2^N-5, H_3=6*4^N+74*3^N-31*2^N-9. For growing m, top r=m+1 with c=m!, next c=(m-1)![2^m(m-1)^2+m²+3m-1].

THEOREM. If N=(log 2)m² + m log m + c m + o(m) (fixed real c), then
    H_m(N) / [m!(m+1)^N] -> 1+sqrt(2) exp(-c).
If N/m² tends to any fixed c'>log2, ratio tends1; if c'<log2 but positive, ratio diverges, already from second-largest r. Thus the head needs quadratic-in-m giant size before its nominal factorial coefficient dominates. The sqrt2 at the center is an actual second-order log correction, not numerical coincidence.

Proof of tail control: let j=m+1-r>=0. There are m-j internal singleton gaps between giant symbols, each starts A and ends B, so somewhere contains an adjacent A->B transition. Select the first such pair in each gap. The resulting m-j disjoint pairs form a partial matching in the triangular A->B Ferrers board. At most C(m,j)^2 choices of omitted rows and columns. In ascending row order each matched row has at most j+1 available eligible columns: matchings already used at least i-1-j columns before row i, all <=i-1. Thus at most (j+1)^m matchings for each omission pair. Order the extracted pairs (m-j)! ways. Insert all remaining 2j singleton sites into the base word of length 3(m-j)+1; an arbitrary insertion sequence costs at most (5m+2)^(2j), including prefixes/suffixes. This upper bound is injective in the original macro word up to harmless multiple insertion choices. Hence
    c_(m,m+1-j)/m! <= (j+1)^m (C_0 m)^(4j)
for absolute C_0, all j. The normalized j-th term using F_r<=r^N is bounded by right-hand side ×(1-j/(m+1))^N. For j>=2, log(j+1)/j<=log3/2<log2. At N/m² near log2, the upper exponent is <= -delta*m*j + O(j log m), some fixed delta>0, hence all j>=2 sum to o(1). For N/m²>log2 the same bound controls every j>=1. For any r<=m+1, F_r/r^N = probability all r boxes hit under independent uniform draws; union bound gives 1-O(r exp(-N/r)) uniformly for N>=c' m². Thus the first and second terms have their full exponential asymptotic, with no hidden coupon correction.

Second/head ratio =
    c_(m,m)/m! * (m/(m+1))^N
    = (1+o(1)) m 2^m exp[-N log(1+1/m)].
Since log(1+1/m)=1/m-1/(2m²)+O(m^-3), at the stated centered scale exponent after cancellation is -c+(log2)/2+o(1), giving sqrt2 exp(-c). Below the scale with c'<log2, second term alone diverges exponentially. All coefficients are positive in the path-cover expansion, so no cancellation invalidates the lower bound.

Finite staircase check using exact BigInt Stirling recurrence and the full rows of 075: at N rounded to (m log2+log m)/log(1+1/m), normalized ratios for m2..7 are 1.451,1.518,1.545,1.635,1.662,1.733 trending toward 2 (this alternate center shifts c by (log2)/2). Exact proof is asymptotic, not based on fitting. This establishes a quantitative micro/macro rank transfer boundary and the reason a second path-cover coordinate persists at scale m². No global Chan-Pak proof.
