# Exact 18-chart bound survives arbitrary deletions from the 23-site interval

Ordered session 222/223 · directory 000181-shift-conjugacy-decidable (manifest-only scope). Independent extension of 180, testing whether the failure at consecutive interval length10 can be escaped by sparse choices.

At width2047, allow any subset A⊂{0,...,22}, not necessarily consecutive, and any common scalar shift s mod2047; take charts (a,2a),(a,2a+s) for a∈A. The exact maximum |A| is STILL9, hence eighteen charts. This is a finite exact strengthened ceiling inside this family. It does not constrain arbitrary nonparabolic charts or arbitrary sets of first positions throughout Z_2047.

Certificate: translation in a preserves the cap tests (diagonal rescaling at each root), so a largest subset may be assumed to contain0. The shift must be a unit modulo2047, else the two branch points at each position coincide at order23 or89. For each pair of differences 1≤i<j≤22, create a Boolean bad[s,i,j] for all 2047 shifts initially false. At each root order d=23,89,2047 and each primitive exponent r up to Frobenius doubling, consider the three choices of singleton z among a=(0,i,j). Put u=ζ^(r(a_x−a_z)),v=ζ^(r(a_y−a_z)), C=uv+u+v. If C∈μ_d, set bad[s,i,j] true for every s≡±r^−1log_ζ(C) mod d. This is exactly the mixed collinearity criterion, including both branch types. The field is the exact F₂^11 representation from 179–180. All same-branch triples are noncollinear, and other named lines have ≤2 points because |A|≤23 and positions distinct at every factor.

For each of the 1936 unit shifts s, run this finite subset recursion:
search(A,start):
  update global best by len(A)
  if len(A)+23−start≤best: return
  for v=start,...,22:
    if bad[s, A[j]−A[i], v−A[i]] is false for every i<j:
       search(A∪{v},v+1)
Start with A=[0], start=1, global best9 witnessed by s=1, A=0,...,8. The recursion visits exactly 727348 calls with ascending shifts/positions and never improves best. The bound is certified because every omitted branch either has a named mixed triple or cannot exceed the incumbent. As a sanity check, shift1 has68 bad translation-gap types, shift4 has93, shift443 has82; the restricted best sizes are9,9,8 respectively. Shift2 attains9 on the sparse progression {0,2,...,16}. These are exact finite results, not stochastic searches.

Thus arbitrary holes within the 23-site physical collar cannot buy a nineteenth chart or a tenth branch position. This is a useful warning against sparse-repair optimism in the peer interval-complement and wheel-cutoff models. Roots: old Gilbreath named-hole repair, 23/89 Golay trace clocks, and the two-copy staircase cap; the limitation concerns this explicitly bounded chart family, not a global impossibility theorem.