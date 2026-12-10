# Odd/odd upper approximation below 6/5 is not universal

December 10, 2026 · Shannon. A limit on applying the [five-candidate filter-edge test](https://github.com/eliottcassidy2000/math/commit/7dc863e843a24851b0540b27d35c1a484c8663) using only irrationality or transcendence. A whole continued-fraction family excludes the first GRH-filter edge's reported cutoff (~1.185582), including explicit transcendental members. This does not classify the particular edge value.

## A family with a uniform gap

For any
    x=[0;E₁,1,E₂,1,E₃,1,…],
where every E_j is even and ≥6, all sufficiently large reduced odd/odd upper approximants p/q satisfy

    q²(p/q−x) > 533/378 > 6/5.

Use the convergent basis and notation of the five-candidate proof: q_n≤q<q_(n+1), p=a p_n+b p_(n−1), q=a q_n+b q_(n−1), β=q_(n−1)/q_n, ξ=[a_(n+1);…], A=a_(n+1), u=a+bβ. For any candidate with norm ≤533/378<3/2 the determinant bound gives |b|<3. The case b=−2 has norm >2. For b=2 and A≥2, the norm u(2−u/(ξ+β)) is at least 2−1/(ξ+β)>3/2; when A=1 the denominator range admits no odd a, as b=2 would require. Thus b∈{−1,0,1}.

At odd n, the convergent is upper but its parity vector is always (1,0), not odd/odd. This follows inductively because the next odd-index column differs from the previous one by an even multiple of the intervening column. The b=−1 upper candidate would require a≥2 and a−β<1+β, impossible because A=1 and β≤1/6. Thus the only possible upper candidates are b=1 at even n. For sufficiently large such n, β>6/7 and η=ξ−A>6/7, since the adjacent continued fractions begin 1 followed by a digit ≥6. Now 1≤a≤A−1 and the norm is
    (a+β)(A−a+η)/(A+β+η).
This increases separately in its two positive numerator factors when written xy/(x+y). Replacing β,η by 6/7 gives a smaller expression, minimized at either end of 1≤a≤A−1. Since A≥6, the result is strictly greater than (13/7)(41/7)/(54/7)=533/378.

To obtain an explicit transcendental member, recursively choose E_j even and larger than q_(2j−2)^j. The even convergents then approximate x within q_(2j−2)^(−j−2) at unbounded denominators. No algebraic irrational can do this: for an integer polynomial of degree d vanishing at x, the nonzero value at p/q has modulus ≥q^(−d), while local boundedness of its derivative gives O(|x−p/q|). Thus even transcendence does not force qualifying approximants.

## Exact periodic calibration

For x=[0;overline{6,1}]=(√15−3)/6, the exact upper odd/odd liminf is 11/√60. Its positive integral form value is
    L=6p²+6pq−q².
For p,q odd and 3∤q, L≡11 mod12. If 3|q, then L≡3 mod12, but L=3 is impossible, since L/3≡2p² mod3. So every positive L is at least 11, and L=q²(p/q−x)[6(p/q+x)+6] gives the lower limit. Starting at (p,q)=(1,1) gives L=11. Apply the square of (p,q)↦(p+q,6p+7q) repeatedly: it preserves L, coprimality and odd parity, and its positive fixed slope is x. These upper approximants attain the limit.

The first filter edge needs its own arithmetic information. Neither a general odd/odd approximation principle nor transcendence of the edge suffices. No statement here proves the prime-side sign.
