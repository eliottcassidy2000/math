# The full cube group forces 48 points and has four minimum-size spherical 7-designs

Let B3 act on S² by all signed coordinate permutations. Among distinct-point, equal-weight B3-invariant spherical 7-designs, **48 points are necessary and sufficient. There are exactly four 48-point configurations in fixed cube coordinates**. One is the union of the two improved snub-cube mirror orbits. Three are not obtained by doubling a single proper-rotation orbit.

This is an independently checkable restricted companion to [the new unrestricted working paper](https://airr.science/papers/ARR-2026-6MTXX8RVF581WV7R/versions/v1/), not an audit of its exclusion of 23 points. The proper-rotation 24-point construction is classical; see [Hardin–Sloane §3](https://arxiv.org/pdf/math/0207211).

## Moment reduction and lower bound

Set (u,v,w)=(x²,y²,z²), e2=uv+vw+wu, e3=uvw. Average monomials under the full signed group. All tests of degree ≤7 reduce to the symmetric polynomials of degree ≤3 in (u,v,w), with u+v+w=1. Thus just two nonconstant averages are needed: e2=1/5 and e3=1/105, by the even monomial sphere moments.

The small orbit sizes are 6, 8, 12, 24. The first three are unique, with respective (e2,e3) values (0,0), (1/3,1/27), (1/4,0). Size 24 occurs with one zero and distinct positive squares, or with two equal positive squares and a different positive third. All three distinct positive squares give size 48.

Below size 48, if only body-diagonal points contribute e3>0, the second moment demands the impossible total N=280/9 (or cannot hold if there are none). Hence there is exactly one 24-orbit of type (t,t,1−2t). Subtract the chosen small orbit contributions and divide by 24, so 2t−3t²=A and t²(1−2t)=B. Eliminating t² and t³ gives (6A−2)t=9B−A. The seven tests below are exact; no denominator vanishes.

| N | A | B | 2t−3t²−A at the forced t |
|---|---|---|---|
| 24 | 1/5 | 1/105 | 6/245 |
| 30 | 1/4 | 1/84 | 15/196 |
| 32 | 7/45 | 1/2835 | 152/2205 |
| 36 | 7/40 | 1/70 | −59733/707560 |
| 38 | 37/180 | 31/11340 | 463643/4665780 |
| 42 | 9/40 | 1/60 | −231/6760 |
| 44 | 47/360 | 29/5670 | −572597/94003560 |

## All minimizers

At 48 points, either take one full orbit, or take two 24-orbits. No subset of the small orbit sizes sums to 24 or 48.

1. **One generic orbit.** The three squared coordinates are precisely the roots of 105z³−105z²+21z−1. Signs alternate at 0, 1/10, 1/4, 1, hence give distinct positive roots. This is the unique generic orbit. The two proper-rotation orbits in it are the classical chiral pair.
2. **One repeated-square orbit and one zero-square orbit.** Solve t²(1−2t)=2/105. On (0,1/2) the left side increases up to 1/3 and decreases thereafter. There are exactly two roots, in (169/1000,171/1000) and (453/1000,455/1000), as verified by substitution. For each, the zero-square orbit is the unique unordered split (0,b,1−b) with b(1−b)=2/5−2t+3t². Both intervals put this right side strictly in (0,1/4), so both yield valid distinct nonsingular 24-orbits.
3. **Two repeated-square orbits.** Let S=t+r and Q=t²+r². The moment equations give Q=(2S−2/5)/3 and S³+(1−3S)Q=2/105. Thus f(S)=105S³−210S²+112S−16=0. Changing signs isolates its three roots in (232/1000,233/1000), (530/1000,531/1000), and (1,2). The first has 2Q−S²<0, and the third violates t+r<1. The middle root has 39/100<sqrt(2Q−S²)<41/100; t,r=(S±sqrt(2Q−S²))/2 are distinct, strictly between 0 and 1/2, and neither is 1/3. There is exactly one unordered pair of orbits.
4. Two zero-square orbits have e3=0, so contribute no further configuration.

## What the mirror split forgets

On the two generic 24-point orbit halves, mean values of every polynomial through degree eight agree. To distinguish them, average over proper rotations and take the reflection-odd part. A polynomial transforming by the determinant character must have only monomials with all exponents odd (by the even sign flips). After extracting xyz, it is alternating in u,v,w, hence divisible by their Vandermonde. The least degree is nine, attained by xyz(u−v)(v−w)(w−u) with opposite nonzero values on the two halves. Agreement at degree eight is not degree-eight design strength: both halves give an e2² average of 1/25, versus 1/21 on S².

The unmarked group is S4×C2 (proper rotations on the four body diagonals, times central inversion). Twisting the C2 coordinate by permutation sign moves the proper-rotation complement to a different complement. The spatial determinant, not the abstract group alone, selects that subgroup. This gives a literal marked counterpart to the [cube/octahedral slab and reflected-cap tournament comparison](https://github.com/eliottcassidy2000/math/blob/c9d2dc92be2e39ac1fbd038b67a0c29726d713e6/research/cauchy-cube-octahedral-slab-three-to-five-tournament-tower.md), not a claim about a later tower rung.
