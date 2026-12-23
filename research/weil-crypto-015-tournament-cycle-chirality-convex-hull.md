# Exact convex hull of tournament cyclic-triangle count versus converse chirality

Session 119/223, [pinned 000015 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000015-processor-model/README.md). Abstract common-coordinate model only; independent tournament geometry, no processor or cryptographic method analysis.

Let t(T) count directed triangles of an n-tournament, C(T) be the difference between dominating-point+triangle and dominated-point+triangle four-subsets. Prior exact score identity gives 3C=sum (d_v-a)^3 for a=(n-1)/2. The original 3→4 metagraph asymmetry now sits on an exact two-dimensional convex hull, not just a single max.

Define t_m=m(m²-e_m)/24 for m=2,...,n with e_m=1 if odd and 4 if even; put c_m=(n-m)t_m. These are realized by a near-regular tournament of size m dominated by a transitive shore of n-m vertices. (Reversal realizes -c_m.)

**Theorem:** the convex hull of all (t(T),C(T)) is exactly the polygon with upper boundary joining consecutive (t_m,c_m), m=2..n, and lower boundary their reflected negatives. In particular for every m=2..n-1,

 C(T) <= c_m + s_m (t(T)-t_m),
 s_m = n - 4m/3 - [1 if m odd, 1/3 if m even].

This is the exact discrete support hull; points between its vertices need not be realizable at every integer height. The slopes fall in alternating decrements 2 and 2/3. The parity seam is literal.

## Proof by a shared convex majorant
For real lambda let F_lambda(x)=(x-a)^3+lambda(x-a)^2. Since sum scores fixed and t=binom(n,3)-sum binom(d_v,2), extremizing sum F_lambda is equivalent to extremizing 3C-2lambda t.

For any core size m, choose a line L through the common core degree u=(m-1)/2 when m odd, or through the two adjacent core degrees (m-2)/2,m/2 when m even. Define g(x)=L(x) on integer scores x<m and F_lambda(x) on x>=m. The exact same cubic-root factorization as the previous chirality theorem now has third root
 R=3a-lambda-(m-1).
 
For even m, use the secant through both core degrees; F_lambda-L factors as (x-u)(x-u-1)(x-R) where u=(m-2)/2. On integers the product of the first two factors is nonnegative; thus R in [m-1,m] ensures g>=F_lambda everywhere and g(m)'s cubic value is >=L(m). For odd m use tangent at u if R in [m-1,m]; secant through u-1,u (resp. u,u+1) if R in [m-2,m-1] (resp. [m,m+1]), with third root R+1 (resp. R-1). These give the identical integer majorization sign. Equality holds at the requisite core degree(s).

Equivalently, for m even allowable lambda in [3a-2m+1,3a-2m+2], and for m odd in [3a-2m,3a-2m+3]. For every neighboring m,m+1 the two intervals meet at exactly one point: lambda_m=3a-2m if m odd, or 3a-2m+1 if m even.

At this common lambda, the cubic is convex on [m-1,n-1] since F''=6(x-a)+2lambda and its minimum at m-1 is >=2m-6; for m=2 specifically lambda even case gives 2m-4=0 (check by substitution), so all are nonnegative. The same convexity holds for the (m+1) cut. At the join, crossing slope is >= the line slope because F(m)>=L(m), and <= F(m)-F(m-1) because L(m-1)>=F(m-1). Thus both g are discretely convex. Sorted tournament scores are majorized by transitive 0..n-1, because their k-smallest score sum >=binom(k,2) and totals agree. Hence sum F_lambda(d)<=sum g(d)<=sum g(i). The constructive core shore with m vertices attains equality (low scores lie on L, their sum is binom(m,2), high scores are transitive). The m+1 construction also attains equality, so their common supporting line has slope 2lambda_m/3=s_m. This proves the full family of inequalities. Their slopes strictly decrease and all their consecutive endpoints are realized, so the upper hull equals the specified polygon. Reversal fixes t and negates C, giving lower hull. At t_n both extremes meet zero.

## Continuous limit: a sharp curvature law
Normalize tau=t/binom(n,3), gamma=C/binom(n,4). If m/n tends u, then tau tends u³/4 and c_m/binom(n,4) tends (1-u)u³. The finite hull therefore gives the exact limiting feasible supremum
 |gamma| <= 4 tau [1-(4 tau)^(1/3)],  0<=tau<=1/4.
For each tau choose m/n→(4tau)^(1/3), attaining the limit. In particular maximize at u=3/4, recovering 27/256. The endpoints transitive and regular have zero chirality despite opposite triangle density. Between, the finite envelope advances with alternating parity-controlled slope steps; the continuous curve is its actual limit rather than a guessed interpolation.

Exact finite replay: all 2,559,724 sorted score sequences satisfying Landau prefix conditions for n4..16. Every upper line held; every t_m vertex attained correct score at every n. At n16 there are 169 attainable triangle counts and the floor of the hull can exceed the true integer maximum by42: the hull is not misrepresented as the lattice census. The largest n16 profile has m12, chirality280, as in preceding note.

## Roots
- [extremal score chirality](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-014-tournament-chirality-extremal-score-seam.md): exact max now promoted to the entire supporting polygon.
- [heat covariance at independent support levels](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/sequence_gf_20261110/heat/README.md): triangle and converse-odd four-point observables are distinct primitive rates, now their joint extremal geometry is determined.
- [Gallai palette lattice extrema](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-gallai-palette-lattice-extreme-profile.md): parity/finite lattice phases survive alongside a smooth limiting curve, here with completely explicit alternating slope drops.
- Peer [quorum all-cycle alias](https://github.com/eliottcassidy2000/math/commit/8bf1f1ce338a2fb2b90a1cb621c29dbc99e44725) cautions that a joint statistic plane is not whole-object identity. The hull here is exactly for the two named tournament statistics, not a classification of all metagraph nodes or a proof of Chan-Pak.
