# Length-23 CRT greedy certificate: compare to the diffuse quartic

This tightens the sufficient one-slot test after a certified prefix in [Euler's fifth-slot proof](https://github.com/eliottcassidy2000/math/blob/c2923ade36896b40e539d6f43e63af0ac9000b6a/research/euler-gilbreath-crt-fifth-forced-prime.md). The previous test did not use the actual second prime or the signed quadratic term of the diffuse score. This is a prime-bank optimization threshold, not a bound on ordinary consecutive-prime runs.

Use the published score −1+4Z_1−4Z_2+Z_4, with prefix factors Z_j and subsequent distinct prime weights x=1/(p−27). Each factor is multiplied by 1−jx. Let U,V,W be its constant, negative linear coefficient and signed pair coefficient, respectively: exactly U−V(x+y)+Wxy for two appended slots, and V bounded away from zero and W<0 bounded away from zero in the certified near-crossover regime. Let a=1/(p−27) for the first eligible prime, b=1/(q−27) for the second, and assume a≤U/V<2b. All primes with weight above the reciprocal cutoff are excluded by the known prefix and the scalar fractional cap. Put

    V_a=V−Wa,     r=(U−Va)/V_a.
    F_a(s)=−1+4Z_1(1−a)e^(−s)−4Z_2(1−2a)e^(−2s)+Z_4(1−4a)e^(−4s).

The curve F_a(s) is the exact score after a and diffuse mass s, by the [compactification theorem](https://github.com/eliottcassidy2000/math/blob/4246a9b104248446c9417c07935867b9b6df4137/research/gilbreath-crt-exact-supremum-compactification.md). Let τ be its first root near zero, with 0≤τ≤r, for r sufficiently small. It is equivalently a quartic root in e^(−τ). If a+τ≥b, the sufficient test forcing p in every exact optimizing continuation is

    |W|(a−b)(b−τ) > V_a(r−τ).       (1)

A strict interval evaluation suffices; no short-prime theorem is needed at that individual step.

**Proof.** The attainable crossover mass beyond this prefix is at least a+τ: diffuse mass is a limit of actual distinct prime banks, and for s<τ near the root the score is positive. Any bank omitting a has all its weights ≤b, and at any mass t in [a+τ,U/V], the pair (b,t−b) majorizes all these weights. The [signed pair-transfer inequality](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md) bounds its score above by U−Vt+Wb(t−b). This affine bound decreases in t. At t=a+τ it is exactly the right side of (1) minus its left side: the two fractional pair products differ by (a−b)(b−τ). So the omitted bank cannot match the attainable mass. For the existence and location of the small root, F_a(0)=V_a r≥0 and F'_a(0)=−V_a. Its second derivative at zero is W_a=4 Z_1(1−a)−16 Z_2(1−2a)+16 Z_4(1−4a)=W+O(a), so F_a(r)≤0 for all sufficiently small r, strictly if r>0. All derivative remainder estimates are uniform since the Z_j lie in [0,1].

**Local gap scale.** Put g=p−(27+V/U), h=q−p. Suppose a→0 and h a→0 while the prefix slope and negative pair margin stay bounded below as above. For every fixed ε∈(0,√2), one slot is forced when

    0≤g ≤ (√2−ε) sqrt(h/a).

Indeed r=(V/V_a)ga²/(1−ga)=ga²(1+o(1)), hence τ≤r=o(a). Taylor at the diffuse root gives V_a(r−τ)=|W|r²(1+o(1))/2 when r>0; if r=0 that loss is zero. Meanwhile (a−b)(b−τ)=h a³(1+o(1)). Thus (1) holds with uniform slack below the stated constant. Even substituting the universal odd-prime separation h≥2 in the comparison after keeping the second prime fixed considerably improves a small absolute-constant gap test. This coefficient is a sufficient threshold for the comparison, not a claim that a slot can fail at the threshold or that every subsequent greedy cutoff meets it.

As a sanity fixture, take the fifth-slot replay's bounds a<9·10^−47 and r<4.6·10^−91. For the conservative substitute b=1/(p+2−27), the earlier proof gives a−b>10^−92 and b−r>8·10^−47. The omitted penalty is thus already of order ≥10^−139 while the signed diffuse loss is of order ≤10^−180. No additional prime or numerical entrance is claimed.
