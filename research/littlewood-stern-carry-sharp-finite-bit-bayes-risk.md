# Sharp finite-bit excess risk for the Stern leftover carry

The [optimal Stern carry threshold](https://github.com/eliottcassidy2000/math/blob/faf18b8de52992537c7a6b2d48481ccddde48224/research/marked-tower-stern-leftover-optimal-carry-threshold.md) bounds the improvement from looking beyond n fractional bits by the mass of the one unresolved bin. That mass can be much larger than the improvement. The two errors inside the bin have almost exactly the same posterior odds. The resulting sharper law, uniformly for 1≤u≤2, is

    0 ≤ error_n(u) − error_∞(u) = O(3^(−n)/(n+1)).

The rate is sharp as a **uniform-in-u** bound: a sequence of tilts in [1,2] attains a positive constant times 3^(−n)/(n+1). If the critical address has an eventually alternating binary tail, the sharper rate at that fixed tilt is instead Θ((3φ)^(−n)), with φ the golden ratio. For dyadic thresholds the excess is exactly zero once resolved.

## The determinant is the missing factor

Use the conditional bin measures ν₀,ν₁ and the two unit shears from the threshold proof. Write the transfer for the one unresolved prefix w as M=[[a,b],[c,d]], with determinant one. Let r=e^u and express the threshold odds in its local projective coordinate t>0:

    r=(c+d t)/(a+b t).

On that bin, after identifying the remaining fractional suffix with y∈[0,1], the signed difference of the two tilted carry measures has exact form

    const_u · 3^(−n) /(a+b t)
      · exp(−u (start(w)+2^(−n)y)) · (ν₁(dy) − t ν₀(dy)).

Indeed the raw row difference has coefficients c−ra=−t/(a+bt) and d−rb=1/(a+bt). The factor const_u is the common normalization and is uniformly bounded above and below on a compact u interval. Finite resolution chooses one carry for the entire bin. Infinite resolution separates the positive and negative parts. The difference in errors is exactly the smaller of the masses of the positive and negative variations of the displayed signed measure.

Thus the excess is at most a constant times 3^(−n) min(1,t)/(a+bt)≤const·3^(−n)/(a+b). For 1≤u≤2 the unresolved address cannot start with more than seven zeros, because the odds interval of 0^k is [k,∞], and it cannot start with one. Once a first one is read after the leading zeros, a and b are positive integers and every later shear increases a+b by at least one. This yields the stated uniform rate, with the bounded early n absorbed into the constant.

## Sharpness and a different fixed-phase exponent

At length n use the prefix 0³1^(n−3). Its upper row is (1,n−3); take the threshold at its mediant, t=1, with r=3+1/(n−2), hence u∈[1,2] for n≥3. The signed measure ν₁−ν₀ has positive and negative masses each 1/3: its signs split at the first bit and the two halves follow directly from the shear matrices. The tilt factors stay uniformly positive. The exact bin formula therefore gives the lower bound of order 3^(−n)/(n+1).

For an eventually alternating unresolved address, the suffix odds alternate between φ and 1/φ, and a+b grows as Θ(φ^n). For either suffix odds t, both signs of ν₁−tν₀ have positive mass, since dyadic endpoint bins give ratios arbitrarily close to zero and to infinity. Therefore the smaller signed mass stays bounded below and above after its common denominator is removed, proving the fixed-phase exponent. The “Fibonacci” rate for maximum bin mass and this one for excess decision risk have opposite φ factors: more occupied bins can have less ambiguity per unit mass.
