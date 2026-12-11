# Unit-conditioned nearby gonality reads have a clean composite law

The [prime shear formula](https://github.com/eliottcassidy2000/math/commit/e074b6f2f38486b9e40ae6c9c8377c0accd037e0) counts joint short pencils by the intersection of sheared diamonds. Over a composite modulus the slope and **every shifted slope** must be a unit. This adds genuine congruence restrictions; for example consecutive slopes are impossible at an even modulus. After conditioning on the surviving slopes, all those local factors cancel from the leading joint law.

Fix a finite integer offset set B containing 0, with spread D=max B−min B. Let U_B(n) be the residues s for which s+r is a unit mod n for every r∈B. Put G(s)=min{|x|+|y|:(x,y)≠(0,0), y≡s x mod n}; by the flat-Hodge width theorem it is the gonality at a unit slope. For integer R≥2 with R² max(1,D)<n,

    # {s∈U_B(n) : G(s+r)≤R for all r∈B}
      = |U_B(n)| · [2R²/((D+2)nζ(2))] + O_(B,ε)(R n^ε).

The factor |U_B(n)|=n product_(p|n)(1−ν_p/p) is exact, where ν_p=|B mod p|. It depends on intermediate offsets even when the geometric term sees only the extremes. In particular along admissible moduli the conditional joint law is the same small-threshold area law as at primes. If ν_p=p for any p dividing n, the exact count is zero.

## The common rational ray and its local unit test

Each short vector at slope s+r maps to L(n,s) by (x,y)↦(x,y−r x). If two such images were independent, their determinant would be a nonzero multiple of n. For horizontal absolute coordinates a,b≤R, its absolute value is at most R(a+b)+(D−2)ab≤R² max(1,D), by maximizing a bilinear expression on [0,R]². Hence all images lie on one rational ray. Write its primitive representative as (x,y) with x>0. Its first lattice point has dilation d=n/gcd(n,y−s x); the dilation is unchanged by shifting both the slope and the vector. Therefore the exact finite count sums the number W(d;x,y) of admissible unit slopes over primitive pairs and d|n such that

    d (x+|y+r x|) ≤ R for every r∈B.

No slope is counted twice. The resulting polygon at d=1 with x>0 has row length 2R−(D+2)x, up to x=2R/(D+2), so its area is 2R²/(D+2). All intermediate norm inequalities follow from the two extreme offsets.

For p^a||n and j=v_p(d), let A_p be the p−ν_p allowed slope residues mod p. Set b_p=1 if x is a unit mod p and y/x∈A_p; otherwise 0. The exact local factor in W is

    j<a:   φ(p^j) b_p;
    j=a:   p^(a−1)(|A_p|−b_p).

The first line imposes exact agreement depth a−j; the second simply excludes agreement mod p if it would have been allowed. CRT multiplies these factors. This is the arithmetic distinction from the single-slope dilation test.

## Averaging the marked masses

Among primitive residues modulo p, the indicator b_p has mean (p−ν_p)/(p+1): for each x≠0 there are p−ν_p permissible y, out of p²−1 primitive pairs. Thus the local averages of W relative to ordinary coprimality are

    β_(a,j) = (p−ν_p)/(p+1) times φ(p^j) for j<a, and times p^a for j=a.

Let β(n,d) be their product. The weighted primitive count in the polygon at scale R/d is its area times β(n,d)/ζ(2), plus O_(B,ε)(R n^ε). To see this for an individual d, expand each local factor into indicators of homogeneous linear congruences on (x,y), with total coefficient weight at most d·C_B^ω(n). For instance b_p tests that x≠0 and none of the linear forms y+r x vanish modulo p. Each conjunction defines a sublattice of Z². Möbius inversion for coprimality reduces its points to a scaled polygon at radius R/(d l) for a divisor variable l, with a (possibly different) homogeneous congruence sublattice. The count in such a lattice is its area divided by the covolume, with boundary error O_B(R/(d l)+1) uniformly: slice at the horizontal coordinate period, count one vertical progression per slice, and use the bounded variation of the polygon's slice lengths for the area sum. Summing l≤R/d costs a logarithm; the omitted area tail costs O_B(R/d), since the rescaling includes l² in its denominator. The CRT/Möbius local density is precisely the primitive-residue average above. Multiplying by the coefficient mass and summing d|n absorbs all divisor and logarithmic factors into n^ε.

Extend the area sum to all d|n at the same cost, since β(n,d)≤d and a primitive pair here requires d≤R/2. Finally

    Σ_(j=0)^a β_(a,j)/p^(2j)
       = (p−ν_p)/(p+1) · (1+1/p) = 1−ν_p/p.

The Euler product is exactly |U_B(n)|/n, explaining the cancellation. For fixed B along admissible n, |U_B(n)|=n^(1−o(1)), so the error is negligible at any fixed positive scaled threshold satisfying the determinant guard. This is a finite composite extension, not a Haar independence assertion.

The exact (unaveraged) CRT count matched direct joint shortest-vector enumeration in 3,746 cases with n≤160, including forbidden even-modulus banks and some sets with negative offsets.
