# Rational Type II labels: consensus below the square-root scale

**Structural theorem.** Fix m≥4, ε>0, and A≥0. On all but at most (log K)^A rows 1≤Y≤K, assign a reduced signed rational u/v, v>0, with height max(|u|,v)≤K^(1/2−ε), valid in the sense vp≡u mod mY−1 for one common integer p. Labels may vary freely by row and with K. Then one rational occurs on

    K − O_{m,ε,A}( K (log log K)^3 / log K )

rows. The exponent 1/2 is sharp: for infinitely many K there are total assignments of height √(mK), valid for arbitrarily large primes, in which no single rational occurs on K−o(K) rows.

This sharpens the *structural* conclusion in the [finite-menu rigidity](https://github.com/eliottcassidy2000/math/blob/c654d72463bc37f8d992a2d77c8c362f4d2110b4/research/erdos_straus_finite_rational_menu_rigidity_20261214.md) and [composite-divisor gluing](https://github.com/eliottcassidy2000/math/blob/10770084698f788c63a27c2a1ab785798070ff29/research/erdos_straus_growing_height_rational_menu_divisor_gluing_20261214.md). The [universal short-window count](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md) is already sharper than any consequence for counts here. Consensus describes the *labels*, not a first-witness theorem for Erdős #242. Holes are only bounded polylogarithmically; compare [the sieve for arbitrary holes and smaller heights](https://github.com/eliottcassidy2000/math/blob/6c0360bb8bc3b8d08fb76dec191b9b82395cf8d2/research/erdos_straus_partial_and_growing_rational_menu_sieve_20261214.md).

## Stack the cofactor congruences instead of requiring one large overlap

Let H be the allowed height, T=ceil(2H²), D_Y=mY−1, and choose q≡1 mod m just above T. If two labeled rows share a divisor d>T of their D_Y, their cross determinant has absolute value at most T and is divisible by d, so the labels agree. This works for composite d and does not invert any label denominator. The q-rows therefore carry one label ρ*; at least one such row is labeled since K/q grows as a positive power of K.

Set U=(log K)^A and L=ceil((log K)^(A+2)). We first show that **every labeled row with any divisor d in (T,K/L] carries ρ***.

1. For every integer a≤mL coprime to m, there is a labeled relay row with D_Y divisible by lcm(q,a), since the number of available relay rows is at least floor(K/(qa))>U. It follows that p satisfies ρ*'s congruence modulo a.
2. Fix d in the displayed interval and coprime to m. Write a₀ for the least positive cofactor with a₀d≡−1 mod m. The first L cofactors a₀,a₀+m,…,a₀+(L−1)m are all at most mL−1, and each gives a row since ad≤(mL−1)d<mK. At least L−U of those rows are labeled, with a common label ρ_d by the shared divisor d. For each surviving cofactor a, the determinant of ρ_d and ρ* is divisible by a, using step 1.
3. The lcm of the **full** cofactor progression is at least its product divided by (L−1)!, hence at least m^(L−1). To see this prime by prime, choose a term with maximal valuation; any other term's valuation is at most the valuation of its difference from the maximal term. Primes dividing m occur in no term, and the other differences have valuation equal to that of their index differences. Those index differences have product i!(L−1−i)!, dividing (L−1)!. Removing U cofactors reduces the lcm by at most (mL)^U. The surviving lcm is still greater than T, so the determinant vanishes. A given labeled row with d then has label ρ_d=ρ*.

A single cofactor need not be large enough to identify two rationals. The entire progression supplies the large modulus, including after the allowed holes.

## Almost every row has a divisor in the working range

Ignore Y≤K/(log K)^3. Let w=2mL and z=exp(log K/(log log K)^2). If a prime ℓ in (w,z] divides D_Y, the divisor d=D_Y/ℓ is at most K/L and greater than T, uniformly at H≤K^(1/2−ε). Thus every remaining exception avoids this whole prime interval.

Here an elementary truncated sieve suffices. For each of these primes, D_Y=0 modulo that prime is one forbidden residue of Y, since the primes exceed m. An intersection indexed by a product e has K/e+O(1) rows by CRT. Apply the even Bonferroni truncation at 2r with r a sufficiently large constant times log log K. There are at most (2r+1)z^(2r)=K^{o(1)} terms of arithmetic error. In the reciprocal main sum, the truncation differs from the full product by at most sum_{j>2r} S^j/j!, where S is the sum of reciprocals of primes in the interval. The classical Mertens estimates give S=O(log log K); choosing the constant in r sufficiently large makes this tail smaller than (log K)^(-3). The product itself is O(log w/log z)=O_A((log log K)^3/log K). This proves the stated exception bound, and the U holes are smaller than that error.

## Counterexample at square-root height

Take b=m^j, K=b²/m, and a prime p satisfying bp≡1 modulo the lcm of all D_Y for Y≤K. This is a reduced progression, since b is coprime to every D_Y, so there are arbitrarily large such primes. The base label is 1/b on any row.

For integers b/2<u≤b and 1≤v<b with v≡1 mod m and gcd(u,v)=1, use the alternative label u/v on

    D_Y = b u − v,   Y = (bu−v+1)/m.

These rows are distinct by division with remainder in base b, are all in the upper half of the window, and the labels have height at most b. They are valid because v≡bu mod D_Y and p is the inverse of b there. Each alternative rational occurs once. A positive fraction of the candidate pairs are coprime: for primes ℓ not dividing m, the number of pairs with ℓ|u,v is at most (b/(2ℓ)+O(1))(b/(mℓ)+O(1)). Summing the main terms multiplies b²/(2m) by at most Σ_{n≥2}n⁻²<1, and the errors total O_m(b log b); primes dividing m cannot divide v. Thus Ω_m(K) rows can receive their distinct alternatives. Keep the base fraction on the rest. The largest chart now misses a positive fraction of the rows despite total labeling and height b=√(mK).

This sharpness concerns label dominance, not saturation of the Type II witness bound. The composite cofactor lcm is the retained structural mark: it glues many weak comparisons into one strong comparison without demanding that the witness on a row come from a given rational.
