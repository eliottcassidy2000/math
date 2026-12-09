# Eight cases: the Moore, plane-colouring and planar Jacobian bridges

2026-12-09. The three bits are M: a diameter-two degree-57 Moore graph exists; q: the unit-distance chromatic number of the plane is 6 or 7; J: the usual complex constant-Jacobian conjecture in dimension two is true. Pinchuk's real nowhere-zero-Jacobian example does not decide J. See [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf), [the six-colour lower bound](https://github.com/openai/math/tree/main/preprints/The-Euclidean-plane-is-not-five-colorable-September-23-2026), and the repo's [planar port Jacobians](../chanpak_planar_prime_ports_20261123/README.md), [rooted Moore matching charts](../primitive_tournament_moore_holonomy_20261208/README.md), and [Collatz square charts](../collatz_jacobian_glued_square_20261209/README.md). The following implications constrain particular encodings. They do not settle which worlds are logically possible, or Chan–Pak or Collatz in any of them.

| M | Plane q | J true | J false |
|---|---:|---|---|
| No | 6 | No Moore host; planar parallel-rail lift impossible | No Moore host; Jacobian gives no general inversion guarantee |
| No | 7 | No Moore host; planar parallel-rail lift impossible | No Moore host; Jacobian gives no general inversion guarantee |
| Yes | 6 | ≥4,605 Moore edges would have to lose unit-distance status; planar parallel-rail lift impossible | Same ≥4,605 loss; Jacobian gives no general inversion guarantee |
| Yes | 7 | ≥2,090 Moore edges would have to lose unit-distance status; planar parallel-rail lift impossible | Same ≥2,090 loss; Jacobian gives no general inversion guarantee |

In every J-false entry, failure of the conjecture somewhere does not imply a Collatz rail lift exists. In both M-true entries the full odd-cycle conflict representation is also impossible.

## 1. A quantitative Moore-to-plane obstruction

If the degree-57 graph exists, it has N=3250 and adjacency A with A²+A=56I+J_all-ones. On the complement of the all-ones line it has eigenvalues 7 and −8. For any vertex set C with indicator u and c=|C|, the decomposition u=(c/N)1+v gives
\[
2e(C)=u^{T}Au\ge 65c^2/N-8c.
\]
In particular an independent set has size at most 400, so the graph needs at least ceil(3250/400)=9 colours. This already forbids any graph homomorphism into the plane's unit-distance graph, even with overlapping images of nonadjacent vertices.

More quantitatively every q-colouring of its vertices has at least N(65/q−8)/2 monochromatic edges by summing and applying Cauchy–Schwarz. An arbitrary placement in a q-colourable plane gives such a colouring by pullback, and no monochromatic edge can be unit-distance. Ceiling gives the two lower bounds in the table. No faithfulness or injectivity of the placement was needed. Thus the 6-vs-7 bit changes the error budget but does not unlock an exact direct placement in either case.

## 2. Why the literal Chan–Pak transfer also stops

The tournament's full odd-cycle conflict graph Ω has one vertex for each directed odd cycle and connects two when they intersect. The path-count identity is H=I(Ω,2), where I is the independence polynomial. The prior [triangle-free conflict theorem](../session313_zeckendorf_target_selection_20261113/FIBONACCI_CONFLICT.md) states that if Ω is triangle-free it is a disjoint union of K1 and K2. In outline, a strong component on at least five vertices supplies a directed odd cycle missing at most one vertex and also two intersecting directed triangles; these three cycles intersect pairwise. The smaller strong components give at most K1 or K2. Therefore the whole triangle-free sector gives only 3^a5^b, by evaluating the two factors at 2. Petersen, Hoffman–Singleton, and any degree-57 Moore graph are connected triangle-free graphs of greater order. None can be the full Ω. This rules out the direct compiler, not a marked subgraph construction with controlled extra odd cycles. Even in this tractable sector chromatic number alone does not determine H.

## 3. The exact conditional Jacobian implication

Suppose a complex polynomial F=(P,Q) on the plane has a constant nonzero Jacobian and preserves the two marked horizontal rails y=0 and y=1 in the sense Q(x,0)=c0 and Q(x,1)=c1 (constants; it is not necessary to assume they are distinct). Let P(x,0)=x/2 and P(x,1)=(3x+1)/2. It would be enough to assume these P equalities on the appropriate infinite parity subsets, since polynomial interpolation extends them to each rail.

If J holds, F is a polynomial automorphism. For an automorphism Q−c0 is an irreducible polynomial (a coordinate translate). It vanishes on y=0, so it is a nonzero constant multiple of y. Constant determinant then makes P_x constant throughout, contradicting the slopes 1/2 and 3/2. Therefore **a planar constant-Jacobian lift of this precise rail form would refute the planar complex Jacobian conjecture**. This is not a general no-go for nonlinear state encodings or a reduction of Collatz to J.

A spare coordinate really changes the representation. Use (x,z,y); pick polynomials a(y), b(y) interpolating the slopes and inverse slopes at y=0,1. The polynomial elementary-shear product E12(a)E21(−b)E12(a)W^(-1), W=[[0,1],[-1,0]], in the (x,z) block is in SL2 and becomes diag(a,b) at either marked rail (where ab=1). Translate the first coordinate by y/2 and leave y fixed. This gives a genuine polynomial automorphism in three dimensions implementing both local branch laws on the rails. It still does not update y to the next parity: reversible storage and arithmetic branch choice are different. This is one literal reason for the 2D-versus-3D difference, independent of the global complex conjecture.

## 4. A constructive Collatz result valid in all eight cases

Every finite binary parity word has infinitely many positive completions reaching 1. More generally, fix a target y>0 coprime to 3. Write the length-k word's affine formula as (3^s x+C)/2^k, where s counts odds. If s>0 then C is a unit mod 3: its last odd summand is a power of 2 and all previous terms are multiples of 3. Choose j so that
\[
 2^{k+j} y\equiv C\pmod{3^s},\qquad
 x=(2^{k+j}y-C)/3^s>0.
\]
There is one exponent class mod 2·3^(s−1), since 2 generates the units modulo 3^s (valuation of 4^(3^a)−1 is a+1). Adding periods gives infinitely many positive x. If s=0 no congruence is needed. The divisibility equation mod 2^k puts x in the unique parity cylinder, since 3^s is odd and the actual word inputs satisfy that same congruence. Thus T^k(x)=2^j y and j even steps reach y.

In particular the basin of 1 is dense in binary parity history, although density in this topology does **not** show that every positive integer belongs to the basin. This is stronger than merely exhibiting many formal charts: even a finite slope-surviving prefix has an actual convergent positive completion. It makes precise why a bounded list of local Moore charts, colouring signatures or nonsingular lifts cannot witness a divergent seed just by looking at a finite parity pattern. The missing proof is still a constraint on one address across infinitely many scales. The [replay](replay.js) checks 6,138 such physical completions.
