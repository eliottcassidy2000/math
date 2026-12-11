# Symplectic rank sets the exact denominator of equivariant gain-star insertion

The [cyclic gain-star calculation](https://github.com/eliottcassidy2000/math/commit/74e12a42901ce70acb91fbe9b2c23f42ee4ff029) extends to elementary abelian rotations in a way that separates two different obstructions. Let p be odd and H=F_p^d act regularly on its own set of vertices. Given an alternating form B of rank 2r on H and a linear form ℓ, one can build an H-invariant switching class of skew gains whose minimal p-denominator for an H-invariant marked star law of total mass one is
```
p^(r+1)    if ℓ is nonzero on rad(B);
p^r        otherwise.
```
This is exact even for rational signed laws. The result concerns marked star equivariance under H, not the Smith factors of unmarked deletion.

## Build the board from a carry and a skew form

Write h and k as coordinate vectors with entries 0,…,p−1. Let ω(h,k) be half B(h,k) plus the sum of ℓ's coordinate coefficients times the coordinate carries floor((h_i+k_i)/p), all in F_p. This is a normalized two-cocycle by the ordinary carry associativity. Put a(x,y)=ω(x,y−x), and define the skew board A(x,y)=(a(x,y)−a(y,x))/2. The cocycle identity shows
```
A(h+x,h+y)−A(x,y)=ω(h,y)−ω(h,x).
```
Hence every translation fixes its switching class. The induced affine action on star potentials modulo constants is, up to a uniform sign convention, x↦h·x+s_h, where s_h(v)=ω(h,v−h). These lifts satisfy s_h+h·s_k−s_(h+k)=ω(h,k)·1, so the constant ambiguity is exactly the original cocycle.

## Exact star stabilizers

For any subgroup K, a fixed star is possible precisely when ω restricted to K becomes a coboundary. Indeed, fixed means h·x+s_h−x=c(h)·1, which forces the coboundary equation for c. Conversely, given c, correct s_h by c(h), obtaining an ordinary cocycle in the coordinate functions. The K-action on vertices is free, so choose x at one representative per K-orbit and propagate by the affine equation; the cocycle makes this consistent. Thus each permitted c has p^(|H|/|K|−1) potentials modulo global constants, and the number of permitted c is p^dim K when nonempty.

For our ω the central extension has commutator B and an order-p lift of h precisely when ℓ(h)=0: the alternating part vanishes on multiples of one vector, and the p-fold coordinate carry is its coordinate modulo p. Hence the restriction splits exactly when K is B-isotropic and contained in ker ℓ. Necessity follows from the commutator and pth power. Sufficiency holds because the restricted extension is then an abelian group of exponent p, hence a vector space, with a complementary section to its central line.

If ℓ is nonzero on the radical, an isotropic K inside ker ℓ can use at most dim(rad B)−1 radical directions and r symplectic directions, and this bound is attained by choosing a Lagrangian upstairs and adjusting its lifts by a radical vector on which ℓ is nonzero. If ℓ vanishes on the radical, include the entire radical; if ℓ is nonzero on the symplectic quotient its kernel is the symplectic orthogonal of a vector, so contains a Lagrangian containing that vector. Thus the largest stabilizer dimension is d−r−1 or d−r, respectively. Orbit sizes are indices of stabilizers. Every invariant rational signed rule is constant on each orbit, and the minimum orbit size, a pure power of p, divides all orbit sizes. A uniform rule on one minimum orbit attains the denominator bound.

## Full orbit sizes, not only the smallest

Let N_s be the number of s-dimensional isotropic subspaces inside U=ker ℓ, where U=H if ℓ=0. Then the number E_t of stars of stabilizer dimension exactly t is determined by Gaussian binomial inversion of
```
N_s p^(p^(d−s)−1+s) = sum_(t≥s) [t choose s]_p E_t.
```
Divide E_t by p^(d−t) for the number of orbits of that size. To compute N_s, let z be the radical dimension of the restricted form on U and let its nondegenerate quotient have rank 2r'. For each j choose the j-dimensional intersection with the radical, choose an isotropic (s−j)-space in the quotient, and choose its lift as a graph into the remaining radical. Thus
```
N_s = sum_j [z choose j]_p I_(s−j)(2r') p^((s−j)(z−j)),
I_k(2r') = product_(i=0..k−1) (p^(2(r'−i))−1)/(p^(k−i)−1)
```
with I_0=1 and I_k=0 for k>r'. The product counts ordered isotropic bases and divides by the number of bases of a k-space.

On the 9-vertex ternary board, literal enumeration of all 6561 marked stars in each of four cases gave maximum stabilizer orders 9,3,3,3, for (rank B, ℓ≠0)=(0,no),(0,yes),(2,no),(2,yes). The numbers of stars attaining those maxima were 9,27,108,27. So the two distinct projective obstructions can have the same minimum denominator while the actual orbit distribution separates them.
