# A four-slot FCC chart for Pollock: exact local image and positive representatives

This combines the [solid parity archive](https://github.com/eliottcassidy2000/math/blob/df984656bd4151e4952c9199d5ea9164b584806d/research/gauss-cubic-parity-voronoi-petersen-square-sum.md), the [Petersen pairing planes](https://github.com/eliottcassidy2000/math/blob/df984656bd4151e4952c9199d5ea9164b584806d/05-knowledge/results/pollock_zero_cube_clebsch_rational_lines_20261210.md), and the [fixed-height dyadic rails](https://github.com/eliottcassidy2000/math/blob/df984656bd4151e4952c9199d5ea9164b584806d/research/pollock-petersen-two-rails-fixed-height-square-root-dyadic.md). It is a fixed first-moment local result, not a proof of the five-tetrahedral conjecture.

Write F(x)=(x³−x)/6. Keep one index y fixed and constrain the other four to sum to 4m. Write the latter as
```
m + ( u+v+w)/2,
m + ( u−v−w)/2,
m + (−u+v−w)/2,
m + (−u−v+w)/2.
```
This is a bijection between integral four-tuples of that sum and the FCC lattice D₃ = {u+v+w even}. Expanding gives the *exact* correction to 4F(m)+F(y):
```
J_m(u,v,w) = [m(u²+v²+w²)+uvw]/2.
```
The coordinate reflection w↦−w changes the correction by uvw and leaves its square moment untouched. A coordinate plane kills that signed term and gives opposite pairs, one of the three Petersen pairings with the same singleton. For example w=0 and (u,v)=(7,−1) or (5,5) both give J_m=25m. In the actual four slots this is the Pythagorean replacement (m±3,m±4) ↔ (m,m,m±5). Both sides have positive tetrahedral indices if m≥7.

The integral model for the dual BCC lattice is the scaled dual {u≡v≡w mod 2}; its intersection with FCC is 2Z³. Restricting to both solids' common register therefore forces J_m even. The full FCC chart does not: the line (1,1,2t) yields m+2mt²+t and that polynomial permutes every residue ring modulo 2^k. Its derivative is odd, and its reduction mod 2 is a translation. The rhombic dodecahedral chart and the scaled truncated-octahedral register are not interchangeable.

## Exact local theorem

The image of J_m at odd p is computed on all triples in Z_p³ because the index-two FCC constraint disappears at odd primes. The only missing local values anywhere are at p=3 when 3 does not divide m: exactly the values of 3-adic valuation one.

For p≥5, write G=2J_m. If p divides m, reduce to the product uvw and choose u=v=1; the w derivative is a unit. If p does not divide m and the target is s mod p, choose w avoiding ±2m and the at most two roots of m w²=s. The remaining form m(u²+v²)+wuv is nondegenerate, and must represent a nonzero value. Over an odd prime field it does: diagonalize, and the two translated square-value sets each have (p+1)/2 elements, so intersect. Any nonzero value has a smooth point, since its gradient cannot vanish away from zero. Hensel lifting supplies every prescribed p-adic value. At p=3 with 3 dividing m the product argument still works.

At p=3 with 3 not dividing m, G≡0 implies that u,v,w all vanish mod 3. Indeed with exactly one or two nonzero coordinates its value is m or 2m; with three, its value is uvw≠0. Thus a zero mod 3 is automatically zero mod 9. Both nonzero residues have smooth points with w=0, using one or two nonzero coordinates. For a target divisible by 9 substitute (u,v,w)=3(a,b,c) and divide by 9. Now the reduction is m(a²+b²+c²), which has a smooth point for each residue, using one, two, or three unit coordinates. This proves the exact claim. In particular for 3|m the Pythagorean coordinate planes miss all 3-adic units, while the full cubic chart covers them: the uvw term is mathematically necessary on this slice.

**Positive, distinct finite-modulus consequence.** Fix any modulus M≥1 and m a multiple of 3 at least 6M+2; set y=2. Every residue N mod M is a sum of five positive, pairwise distinct tetrahedral values at that fixed first moment 4m+2. Combine local solutions by CRT, keeping FCC parity. The congruence J_m mod M is unchanged by shifts of 2M in the coordinates. Choose the three representatives in [0,2M), [2M,4M), [4M,6M), respectively. They are distinct and nonnegative, their sum is <12M, and the four reconstructed indices are therefore >2. Pairwise equality of the four indices would require two coordinates equal up to sign, which cannot happen. This yields actual positive representatives of a residue, not equality at the intended integer.

## Real constraint for a Vieta move

At fixed v,w, a potential second solution with the same correction is u' = −u−vw/m. This is an integer move only if m divides vw, and when that holds it preserves the FCC parity only if vw/m is even. Positivity of the four shifted indices (x_i>0, before imposing x_i≥2) restricts u to the interval (−2m+|v+w|, 2m−|v−w|). Reversing two coordinate signs preserves the cubic, so take v,w nonnegative. If max(v,w)<2m, the interval and its Vieta reflection overlap iff (v+2m)(w+2m)<8m²: the reflection center −vw/(2m) must lie inside. This separates the integral and real tests. Local surjectivity and the overlap alone do not produce an integer point at prescribed height.
