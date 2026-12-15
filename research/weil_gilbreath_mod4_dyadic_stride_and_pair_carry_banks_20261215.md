# Exact carry-site counts for skipped mod-4 Gilbreath apices

The [consecutive-output carry bank](https://github.com/eliottcassidy2000/math/blob/3b7971cbbada3e08fd21f9c76689c1bbfb57c70f/research/gilbreath_dyadic_mod4_shared_row_carry_exact_budget_20261215.md) gives a named mod-4 readout for depth N=2^k. The correction at input row j uses the submasks S(u) of u=N−1−j. If the requested output starts are A, the exact formal site count is C_k(A)=Σ_(0≤u<N)|A+S(u)|; different rows are not identified. Top-row reads are separate. The same formula describes the site addresses on an actual prime segment, not the statistical dependence of their bits.

## Dyadic striding

For any finite T⊂Z, any offset a and 0≤h≤k,
```
C_k(a+2^h T)=3^h C_(k−h)(T).
```
Write u=2^h U+u₀ with u₀<2^h. Its submask address splits into an upper part and a lower part v₀∈S(u₀). Distinct v₀ give disjoint residue classes of the physical read addresses and each class is a translated copy of T+S(U). Summing the factor |S(u₀)| over all lower masks gives 3^h. In particular for 32 output starts at depth 32, strides 1,2,4,8,16,32 require 1,520; 1,896; 2,556; 3,618; 5,265; 7,776 sites, respectively. At stride N and beyond the reads are all disjoint. This works for any offset and does not assume a cyclic window.

## Two outputs at arbitrary distance

For d≥1, the # shared formal sites at separation d is exactly the coefficient H_k(d) of z^d in
```
∏_(0≤b<k) (3+z^(2^b)+z^(−2^b)).
```
Indeed a shared site corresponds to a pair v,w of submasks in the same row with w−v=d. At any bit, a positive or negative mismatch has one possible mask choice. The two equal digit patterns together have three choices: two for (0,0), one for (1,1). This gives the generating product, including all signed representations of d. Its recurrence is
```
H_0(d)=[d=0]
H_k(2e)=3 H_(k−1)(e)
H_k(2e+1)=H_(k−1)(e)+H_(k−1)(e+1).
```
The union has size 2·3^k−H_k(d). Adjacency uniquely maximizes sharing: H_k(1)=(3^k−1)/2. For k≥2 the unique runner-up among positive distances is d=2, giving (3^k−3)/2. For the induction, positive even distances are bounded by three times the nearest-neighbor coefficient one layer down, with equality only at 2. Odd d≥3 add two consecutive positive-distance coefficients, at most the maximum plus the runner-up. For k≥3 this is at most 3^(k−1)−2<(3^k−3)/2; the bases k=1,2 follow from the product. Consequently a gap of two between the outputs costs exactly one more distinct site than a gap of one, at every k≥2.

## What transferred and what did not

The [Rule 90 atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/75917d43bfa357263f5c021fe07c081862359a77/abstract-concepts/rule90-conjugate-clocks-and-arithmetic-carries.md) distinguishes named addresses from arithmetic carries. The [actual-prime Pascal code](https://github.com/eliottcassidy2000/math/blob/f711cecf059cd564b3326547a8eda526c07a7f6b/research/weil_gilbreath_parity_run_periodic_boolean_code_20261215.md) gives the binary mask separately. The [named Witt shortcut comparison](https://github.com/eliottcassidy2000/math/blob/1b8f872b8dba1e0a970545d620987305b195fb14/research/witt_shared_section_arbitrary_stride_exact_carry_20261215.md) motivates comparing reuses only when they are literally the same labeled site. Here the Laurent product is an integer overlap count, not a law for the signs at those sites.

Replay: 378 stride/set comparisons, 282 pair correlations, and 2,040 mod-4 outputs from actual consecutive odd-prime segments. Nothing about long runs or the wall follows without controlling those dependent fold signs. The practical next model test is whether arithmetic structure in the actual fold signs can exploit the exact overlap profile beyond named read reuse.
