# The missing factor three in irreducible cubic return clocks

The maximal-order hypothesis at p≡1 mod 3 in the [projective coset calculation](https://github.com/eliottcassidy2000/math/blob/66187eaaccd745a89fdac7a80245fd47af7810a9/research/euler-chan-pak-tribonacci-projective-cubic-cosets.md) does not occur for the **tribonacci cubic**. There is an exact identity forcing the root to be a cube **inside the norm-one group**. At maximal possible order the same three projective cosets do occur, but each point is visited once, not three times.

## A cubic identity over the integer ring

Let θ³=θ²+θ+1 and put γ=θ²−θ. Direct multiplication gives
```
γ²=θ²−1,     γ³=2θ,     Norm(γ)=2.
```
The norm identity follows by taking the norm of γ³=2θ: Norm(θ)=1 and the rational cube root of 8 is 2. Now assume p≡1 mod 3 and that the cubic is irreducible mod p. Choose a cube root α of 2 in F_(p³), which exists because either 2 is already a cube in F_p or X³−2 is irreducible of degree three. The cube roots of unity are in F_p, so α^p=ζα with ζ³=1, and
```
Norm(α)=α·(ζα)·(ζ²α)=2.
```
Consequently Norm(γ/α)=1 and (γ/α)³=θ. The norm-one group has order p²+p+1 with exactly one factor of three. Its cubes have order (p²+p+1)/3, prime to three. This proves the **unconditional upper bound** on θ's order for every irreducible prime in this congruence class.

If θ attains this upper bound, its projective action is injective on the subgroup it generates (the kernel would lie in the scalar norm-one group of order three). The image is therefore the unique subgroup of index three in the full projective multiplicative group. The line-incidence calculation in the linked note still applies to its coset sizes n_i, including their squared-difference identity; the actual zero-phase count of a marked clock is now n_i, not 3n_i. A nonscalar first derivative leaves a unique projective singular point, so in this maximal-short case **exactly one phase**, in one of the three cosets, is singular.

## Which cosets the actual three skew clocks occupy

Choose the cubic companion and identify the vector (a,b,c) with a+(c−b)θ+bθ² (multiplication by θ sends (a,b,c) to (b,c,a+b+c)). The initial states of the normalized II, IP, PP clocks at s=2 are
```
v_I = 81281 + 94856θ + 95481θ²,
v_M = 82467 + 96660θ + 97335θ²,
v_P = 83673 + 98496θ + 99225θ².
```
They satisfy the exact equality v_M²=v_I v_P in the integer cubic ring. This follows by direct reduction using the cubic, and gives a simple dichotomy away from primes dividing a seed norm: the three cosets are **all the same or all different**. Indeed the quotient of projective points by the index-three orbit group identifies with F_p^×/(F_p^×)³ via the field norm (scalars change the norm by cubes). The middle coset is the midpoint of the two equal-skew cosets in this cyclic group of order three.

For a direct test, the norm ratio Norm(v_M)/Norm(v_I) is 3^6·13339/(11·61·14087), whose 3^6 factor is a cube. Hence all three cosets coincide iff 13339/(11·61·14087) is a cube mod p, excluding primes dividing those norms. For example at p=31 the period is 331=(p²+p+1)/3 and the three phase counts are respectively 12,13,7 (all cosets used). At p=37 the period is 469 and the three counts are all 16 (one coset used). Thus the actual skew-type comparison can distinguish the two cases even though the scalar-multiplier clock never visits all projective points at once.

This corrects the applicable order hypothesis for this cubic, while retaining the previous difference-set calculation of the three coset sizes. It does not address how often the maximal-short order is attained or whether return counts have prime cofactors.
