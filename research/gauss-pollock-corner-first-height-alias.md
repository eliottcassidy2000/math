# First exact height alias at the Pollock corner

Continue [Euler's integer corner fence](euler-pollock-linear-corner-fence-distinct-terms.md). With x=a−u and y=3a−v and fixed u,v≥2, u≠v and u≡v mod 2, the exact gap from the geometric ceiling is

    28a²−Q = 2a L − C,
    L=u+9v, C=u²+3v².

For sufficiently large a all such fixed pairs are valid distinct nonzero packets. In any fixed linear strip Euler bounds the labels independently of a, so eventual equality of two gaps is equivalent to equality of their (L,C) labels.

**Complete alias law.** Distinct pairs with the same (L,C) occur exactly when, for an integer k, they can be written

    L=14k,
    v±=3k/2 ± d,   u±=k/2 ∓ 9d,

where d>0, the entries are integers ≥2 and neither pair has u=v. In addition the pairs must meet the parity rule (automatic for these labels).

Indeed C=L²−18Lv+84v², so a distinct second solution satisfies 14(v+v′)=3L. Coprimality of 3 and 14 forces L=14k. The displayed form follows; its parity is immediate from u=L−9v. Conversely it preserves both L and C. There are never three labels of the same exact gap function.

For even k the step d is at least 1, and u≥2 forces k≥22. For odd k the step is at least 1/2, forcing k≥13. At k=13,d=1/2 the pairs are (11,19) and (2,20). Thus the first repeated affine gap, ordered by its slope as a→∞, is 364a−1204. At every a≥21 this gives two different unordered shifted-index packets (11,2a−11,19,6a−19) and (2,2a−2,20,6a−20) at equal tetrahedral and octahedral totals. The four entries are distinct within each packet for that entire range.

This is an exact height alias after taking the corner limit, not a prime-factor angle coincidence. The slope alone has extra collisions; the constant term separates all but this explicitly reflected pair of roots. This is the same distinction as retaining the mixed bit in a matrix read, now visible in two integer corner labels.

## How many labels does the reflection identify?

Apply the two limits in order: fix a slope ceiling 2B, take a large enough to separate all unequal affine functions under it, then let B grow. For each even L≤B the allowed v are 2≤v≤(L−2)/9, minus at most one u=v; parity is automatic. The number of corner labels is B²/36+O(B). The number of duplicate pairs at L=14k is k/18+O(1), because d has unit spacing and 0<d≤(k−4)/18, except for at most two deleted equality cases. Summing over k≤B/14 gives B²/7056+O(B) duplicate pairs. Thus quotienting loses 1/196 of the corner labels to first order; the number of distinct targets is (195/196)B²/36+O(B). This complements [Riemann's identification of the reflection as a 7-transfer](riemann-pollock-corner-ray-collisions-prime-seven.md). It is an ordered-limit count for the linear corner model, not an asymptotic for all Pollock heights.
