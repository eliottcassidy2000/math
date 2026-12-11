# Exact short-direction intensity for polarized marks in all ranks

The [exact rank-two height law](kaczynski_absolute_shtuka_rank_two_height_all_composite_levels_20261211.md) extends as an exact first-moment law in every symplectic rank. Let U be uniform among free Lagrangians in (Z/d)^(2r) and Λ its integral preimage. Count rational directions, not vectors: let Z_R be the number of primitive integral directions modulo sign having a nonzero Λ-vector of Euclidean length at most R. For all d≥2,R≥1 and fixed r,
 E Z_R = [vol(B_(2r))/(2ζ(2r))] R^(2r)/d^r
       + O_r(R^(2r−1) log(2R) τ(d)/d^r).
In particular at R=t√d with any fixed t>0, the limiting intensity is exactly the primitive-vector Euclidean intensity in the fixed frame, even along arbitrary composite levels. In rank two and t<1 the directions are mutually exclusive, so this is the actual distribution probability. In higher rank the intensity itself is exact asymptotically but multiple isotropic directions can coexist; it is not a probability law without further analysis.

For any primitive integer representative w, the least positive multiplier s with sw∈Λ divides d. At p^k||d the p-exponent a of s has distribution P(a≤j)=p^(r(j−k))/(1+p^(−r)), j<k, and equals one at j=k, by the local primitive-vector count. Let f_d be the product law of s. This gives the exact expectation Σ_(s|d) f_d(s) N_(2r)(R/s), where N_m(Y) counts primitive vectors in the Euclidean m-ball modulo sign. Exactly as in rank two, now with p replaced by p^r,
 E(s^(−2r))=d^(-r).
Also E(s^(−(2r−1)))≤τ(d)d^(-r): each local summand after extracting p^(-kr)/(1+p^(-r)) is bounded by 1 (the factor at exponent j is p^(-(r−1)j) times 1−p^(-r) for interior j, and p^(-(r−1)k) at the endpoint). For Y≥1 use the ball volume estimate plus Möbius inversion:
 N_(2r)(Y)=vol(B_(2r))Y^(2r)/(2ζ(2r)) + O_r(Y^(2r−1)log(2Y)).
The log is only necessary at r=1. Cutting off s>R in the main term costs at most R^(2r−1) E(s^(-(2r−1))), and the lattice-point remainder obeys the same moment bound times log(2R). This proves the formula, with error O_(r,t,ε)(d^(-1/2+ε)) at R=t√d.

There is an exact constraint on the missing higher-rank overlap: whenever R<√d, any two contributing physical vectors in Λ have symplectic pairing divisible by d but absolute value at most R²<d, so their pairing is zero over Z, not merely modulo d. All simultaneously short rational directions therefore lie in an actual rational isotropic subspace of rank at most r. The next higher moment is a count of short isotropic frames, not an independent-events approximation.
