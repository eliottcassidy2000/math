# Five tetrahedra at fixed total index: Petersen transfer and positive local lifts

The ordinary [five-tetrahedron claim](https://vadim.sdsu.edu/maa-pollock-v3.pdf) requires positive indices and exact height, unlike the known four-term signed identity. The following two tests extend the [pair-center work](../05-knowledge/results/pollock_adaptive_centers_20261203/README.md) and [the parity solids](./cubic-parity-voronoi-companion-and-petersen-27-seam.md). They do not prove the unrestricted height assertion.

## A five-vertex identity with actual positive lifts

Write T(u)=(u³−u)/6. Suppose five centered indices a_i sum to 3h. On the ten duads of the five labels put y_ij=a_i+a_j−h. There is the exact **five-to-(ten plus one)** identity:
```
sum_i T(a_i) = T(h) + sum_(i<j) T(y_ij).
```
For a direct proof write a_i=3h/5+x_i with sum x_i=0, and y_ij=h/5+x_i+x_j. The pair-sum operation triples the quadratic moment and preserves the cubic moment on five zero-sum coordinates. The lower-order linear terms cancel and the remaining difference of constant terms is T(h). The preservation of the cubic moment is special to five: on n zero-sum labels the multiplier for cubes is n−4.

Let A be Petersen adjacency and B the unsigned pair incidence. The exact condition on the ten y-pieces is
```
(A+2I)y = h·1.
```
This is not optional. It implies the reconstruction a_i=((By)_i+h)/3, including integrality: summing the eigen-equation gives sum y=2h; using A=J+I−BᵀB gives (By)_i+(By)_j=3y_ij+h, forcing every (By)_i≡−h mod 3. Conversely these recovered indices sum to 3h and give back every y_ij. The affine kernel is the saturated −2 eigenspace. The [four ternary integral seam slots](./petersen-integral-eigenspace-gluing-and-mod-three-jordan.md) explain why reducing the two rational charts separately is not a substitute for the named pair condition.

## An all-moduli theorem with two pairs and one singleton

Fix *any integer* h. Every integer target N is locally a sum of five centered tetrahedra with index sum exactly 3h, even within the two-pair template
```
a = (A+x,A−x,B+y,B−y,3h−2A−2B).
```
Here “locally” means the sum equals N over Z_p for every prime separately, and in congruences over every composite modulus simultaneously. The two charts centers are allowed to depend on the prime. CRT glues the four **named parameters**, not just five unrelated value residues. As a quadratic repair above its base this template sums to
```
2T(A)+2T(B)+T(3h−2A−2B)+A x²+B y².
```

* **Odd primes.** Take B=A with A a unit. The base is
  C(A)=T(3h)−18h²A+24hA²−10A³.
  For p≥5 with p≡1 mod 4, a sum of two squares hits every field element with a nonzero pair, including zero by the split isotropic line. For p≡3 mod 4 and p≥7 choose A nonzero with C(A)≠N mod p; there are more than three choices and C is a genuine cubic. A nonzero quadratic residual is always a sum of two squares over F_p, e.g. by intersecting two translate sets of size (p+1)/2. Either case gives a unit derivative in one offset. At p=3, A=1 and 2 give different bases mod 3, since C(A) ≡ T(3h)+2A³. Select a nonzero residual and apply the same two-square lift.
* **At 2.** Fix A=1. For every h mod 16 the choices B=1,…,7 and y∈{0,1,2} make the base plus 1+B y² hit all residues mod 8. The short exact check is below. Thus choose these and solve for x²≡1 mod 8 with the prescribed full 2-adic target; every unit congruent to 1 mod 8 is a square in Z₂. This pins the two indices 1±x to the even rail locally.

## Positive balanced representatives with an explicit height window

For a modulus M≥1 the local construction fixes residue classes for A,B,x,y modulo 6M. This modulus suffices because shifting any integral argument of T by 6M leaves its value unchanged mod M. When h≥25M, choose A,B as close to u=3h/5 as these residues allow, and x,y as close to zero as possible. All errors are at most 3M. The first four indices deviate from u by at most 6M and the singleton by at most 12M, so all five are at least 2 and sum exactly to 3h. Their tetrahedral sum N' satisfies
```
N' ≡ N mod M,
5T(3h/5) <= N' <= 5T(3h/5)+110 h M².
```
In fact the linear term in the centered expansion cancels by the fixed sum; the remaining absolute bounds are at most (3h/10)·288M² + 576M³ <110hM². The lower bound is convexity on the positive range. When h≥100M all ten pair indices y_ij are at least 2 as well, because their unperturbed center is h/5 and the maximum two-coordinate deviation is 18M.

This covers each class by **positive** representations in one controlled real window and on the exact Petersen slice. It still does not cover every number in that window: the congruence modulus M is much smaller than the uncertainty in N'. The missing step for Pollock is a height-control theorem removing that uncertainty, not another prime-by-prime compatibility check. The [fixed-index uniformity barrier](../05-knowledge/results/pollock_five_uniform_cutoff_minor_mass_center_limits_20261209.md) and [three-angle interval ladder](./littlewood-pollock-growing-angular-three-slot-ladder.md) make the distinction between density and support in a different way.

### Finite dyadic replay

```python
T=lambda n: n*(n*n-1)//6
for h in range(16):
    vals={ (2*T(b)+T(3*h-2-2*b)+1+b*y*y)%8
           for b in range(1,8) for y in (0,1,2)}
    assert vals==set(range(8))
```
This covers all h because T(v+16)−T(v) is divisible by 8 for all integral v. The signed representatives used just for modular tests are replaced by the positive integer lifts in the preceding construction.
