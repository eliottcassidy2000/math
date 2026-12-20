# Exact two-step deficits at widths seven and eight for Erdős #935

[Cauchy's classification](https://github.com/eliottcassidy2000/math/blob/30a4bbfed6c1e74e8fb11c73016c5e0dbb7cc3ae/research/cauchy-erdos935-two-progression-steps.md) isolates widths 7 and 8 as the only failures of saturation for step-1 and step-2 progression tests at widths at least 5. The exact exponents there, in units of χ, are
     
    width 7:  2a+2b+e = 2.735563567… 
    width 8:  4−2λ = √10 = 3.162277660…
     
    λ=2−√(5/2), 
    b=(1−λ+λ²)/(2−λ+λ³), a=1−λb,
    e=(1−λ)²/(2−λ+λ³).

The full bank has k/(2+λ); the two deficits in these units are about 0.15836 and 0.14506. These are exact linear-test-bank results conditional on the same height input, not a pointwise theorem for #935.

## Width seven

Give weight a to the two step-1 rows starting at 0 and 4, weight b to the two step-1 rows starting at 1 and 3, and weight e to the step-2 row starting at 1. The four site loads from the left boundary to the center are a, λa+b+e, a+λb, 2b+λe. The last three equal one by the displayed formulas, and a<1. This proves the lower certificate.

For the upper certificate, use the normalized site-score vector (0,b,a,e,a,b,0). Its sums on the reflected row groups, with per-row weights (1,λ,1), are respectively a+λb=1, b+λa+e=1, 2a+λe≥1 for step 1, and (1+λ)a≥1, 2b+λe=1 for step 2. To verify the two inequalities, 0<b<1/2 and 2/5<λ<1/2 imply a>1−λ/2 and (1+λ)(1−λ/2)>1. Thus the vector passes every test and its total matches the row packing.

## Width eight

Give weight 1−λ to each step-1 row starting at 0, 1, 4, 5, and weight λ to each step-2 row starting at 0 and 3. The four site loads from the left half are 1, 1−λ², 1, 1. The site-score vector (0,0,1,1−λ,1−λ,1,0,0) passes every test. In reflected pairs the step-1 sums are 1, 1, and 2−λ², and the step-2 sums are 1, 1+λ(1−λ). Matching total row weight and site score proves exactness.

Consequently the cost of omitting step 3 is certified by actual nonnegative scores rather than by the infeasibility of perfect saturation alone. No assertion is made that these adversarial scores arise from consecutive integers.
