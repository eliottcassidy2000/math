# The integral Pfaffian overlap has two parabolic rails and a sharp small-cost law

Use [Gauss's four-vertex chart](./gauss_catalan_pfaffian_overlap_all_prime_3_5_7_20261212.md): the Pfaffian is p=1−xz+y and the repeated-root defect is D=(x+z)^2+(y−1)^2. On the same three integer coordinates one also has the exact identity
```
D + 4p − 4 = (x−z)^2 + (y+1)^2.
```
Expanding takes no quotient. The involution (x,y,z) -> (x,−y,−z) exchanges the two circle reads and sends p to 2−p. In particular the real and integral p=0 height floor is exactly D=4, and it is achieved only at (0,−1,0). This gives the infinite-place obstruction in the same frame as the finite Pfaffian overlap.

More generally the real minimum at fixed real p is 4−4p for p≤0, (2−p)^2 for 0≤p≤2, and 0 for p≥2. In the tails equality comes at x=z with x²=−p, y=−1 or x=−z with x²=p−2, y=1, respectively. In the middle put q=xz. If q≤0 the square (q+p−2)² is at least (p−2)²; if q≥0 then (x+z)²≥4q and 4q+(q+p−2)²≥(p−2)². The integral vanishing condition at p≥2 is the strictly thinner square rail p−2=x².

## Exact integral cutoff

For H a nonnegative integer, let R(H) be the sum of the cardinalities of the following two finite shift sets:
```
S_even(H) = {2+Y−k² : k≥0, Y in Z, (2k)²+Y²≤H};
S_odd(H)  = {2+Y−k(k+1) : k≥0, Y in Z, (2k+1)²+Y²≤H}.
```
A positive integer p is realizable with D≤H iff it lies on one of the rails
```
p=j²+c            (j≥0, c in S_even(H));
p=j(j+1)+c        (j≥0, c in S_odd(H)).
```
Indeed take U=x+z and Y=y−1, so p=x²−Ux+2+Y. Flipping both x and z makes U nonnegative and leaves p,D unchanged. Completing the square or pronic product according to the parity of U gives exactly the two forms; conversely choosing the marked U and Y reconstructs x,z,y integrally. For instance D=0 gives 2+j²; D=1 gives 1+j²,3+j² or 2+j(j+1); D=2 gives 1+j(j+1),3+j(j+1); D=3 is impossible. The displayed exact-D lists may intersect a smaller-cost rail, which is why the cutoff uses a union.

For fixed H the number of distinct p in [1,P] obeying D≤H is
```
N(P,H) = R(H) sqrt(P) + O_H(1).
```
Each individual rail contributes sqrt(P)+O(1+sqrt(H)) when 1≤H≤P. Distinct same-parity rails intersect finitely: subtract their quadratic forms and factor a nonzero shift difference. Opposite parities factor a nonzero constant after multiplying by four and completing the odd square. Since the shift differences are O(H+1), every pair has O_epsilon(H^epsilon) intersections for H≥1 by the elementary divisor bound. Summing pair counts bounds all overcount without assuming no triple intersections. Uniformly for 1≤H≤P,
```
N(P,H) = R(H) sqrt(P) + O_epsilon(H^(2+epsilon)).
```

## The angle in the growth of R(H)

In either parity, each k contributes an integer interval with radius sqrt(H−(2k+epsilon)^2), rounded down, about 2−k² or 2−k(k+1); epsilon is 0 or 1. Centers decrease and adjacent spacing is 2k+O(1). Adjacent radii sum to at least this spacing up to k=sqrt(H/5)+O(1), and are smaller afterward. Indeed the exact radii and spacings are monotone in opposite directions, and within bounded distance of sqrt(H/5) each radius differs from sqrt(H−4k²) by O(1). The difference 2sqrt(H−4k²)−2k crosses zero there with derivative bounded away from zero. Left endpoints decrease (the drop in radius between adjacent k is at most the square root of four times the center spacing, which is at most the spacing for spacing ≥4; the first finitely many k are immediate for large H). Thus there is one interval through the transition, followed by disjoint intervals; rounding each radius changes the union count by O(sqrt(H)). The first interval has length H/5+O(sqrt(H)). Summing lengths of the later intervals by a monotone Riemann sum gives, for each parity,
```
H [1/5 + 2 integral_(1/sqrt(5))^(1/2) sqrt(1−4t²) dt] + O(sqrt(H)).
```
In the odd case the shifted radius uses k+1/2, leaving the same leading Riemann sum. The bracket equals half of arctan(1/2). Consequently
```
R(H) = arctan(1/2) H + O(sqrt(H)).
```
In particular if H grows and H≤P^(1/2−delta), for any fixed delta>0 the double limit is N(P,H) ~ arctan(1/2) H sqrt(P). The exact leading coefficient at fixed H is R(H), not its continuous approximation. This turns the integral marking cost into a distinct-integer distribution, separating it from a count of witnesses or of local residue classes.

## Archive routes

[Ramanujan's omitted-point / Pisano-19 study](https://github.com/eliottcassidy2000/math/blob/7efc619b77891ddf165195b3191bca40428bbffb/05-knowledge/results/ramanujan_omission_pisano_19_20261204/README.md) suggested separating marks from their projected outputs. [The CM shared-modulus Smith read](https://github.com/eliottcassidy2000/math/blob/0b2c2616a9b85d08f727b445d5aa8a910af706f5/05-knowledge/results/hilbert12_cm_unit_clamp_smith_tomography_20261210.md) suggested keeping the two parity rails. [Chan–Pak's exponent–dimension ledger](https://github.com/eliottcassidy2000/math/blob/395537b8edc50a89a42bb7742e61c20828620ab3/05-knowledge/results/chanpak_exponent_dimension_20261117/README.md) suggested counting distinct projected integers after subtracting small intersections, rather than counting encodings.
