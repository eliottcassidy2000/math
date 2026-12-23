# Cycle session 29/223 — 000185: sharp concavification of parity cuts and an exact balanced affine-plane gap

Start 157, current 185, next 186. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000185-minimum-bisection-no-ptas) uses a fixed pair-separation quota to make undirected cuts detect parity. Here we prove the exact minimum quota coefficient and compute a balanced finite-field test family. No approximation-hardness improvement or full graph-bisection reduction is claimed.

## Optimal pair quota and explicit cap basis
Take k=2r≥4 binary terminals, let s be the count on side 1, and desired parity b∈{0,1}. Consider cost f_λ,b(s)=λ s(k−s)+1[s mod2≠b]. We ask when this equals a graph cut cost minimized over auxiliary vertices, up to an additive constant, using nonnegative edge weights and optionally sides pinned.

The exact minimum λ is 1, for both b. Necessity: every such projected cut function is submodular, since for two terminal sets we can choose their minimizing auxiliary placements and apply the cut inequality to union/intersection. A symmetric terminal cost must therefore be discretely concave in s. At an interior s of the desired parity (exists for k≥4), its second difference is −2λ+2, forcing λ≥1.

Sufficiency uses the symmetric cap G_j(s)=min(s,k−s,j). The exact identities at λ=1, obtained from successive integer slopes, are

f_(1,0)=4 Σ_{odd j<r} G_j + 2·1[r odd] G_r,
f_(1,1)−1=4 Σ_{even 1≤j<r} G_j + 2·1[r even] G_r.

This is the unique expansion in the r independent cap functions, as their slope jumps are triangular. For j<r realize 2G_j plus constant using two independent auxiliary stars, each connected by unit edges to all k terminals, and one auxiliary pinned toward each of the two sides with weight h=k−2j. Their minimized cost is

min(s,k−s+h)+min(k−s,s+h)=h+2G_j(s).

Scaling both stars by two realizes the coefficient 4 with integral nonnegative weights. For j=r, a single free star with terminal edge weight2 gives exactly 2G_r. Thus the even-target gadget uses r auxiliaries and the odd-target gadget r−1 (construction counts, not a claim of minimality over arbitrary graphs). Additional λ−1≥0 is just weighted terminal-pair edges. The familiar K4 flat cap is f_(1,0)=4G_1, giving the exact 0,4,4,4,0 profile. The even arity 6 profile is 4G_1+2G_3. The quota coefficient 1 is provably sharp, not a choice of normalization.

## Exact balanced gap on binary affine-plane parity
Let N=2^m with m≥3, and take variables f:F2^m→F2. Each affine 2-plane supplies an even parity equation on its four points. Each unordered pair is contained in (N−2)/2 planes, so on balanced terminal assignments (N/2 ones) the total separated-pair quota is exactly ((N−2)/2)(N²/4). Applying the K4 cap gadget to each plane therefore gives the exact parity violation count plus fixed constants, when only the terminals are required to be balanced. This does NOT enforce an unweighted bisection of all auxiliary vertices automatically.

All planes satisfy even parity iff f is affine: use the planes through zero to obtain f(x+y)+f(x)+f(y)+f(0)=0 for independent x,y, with the dependent cases automatic. Thus there are 2(N−1) balanced zero-violation assignments.

The least POSITIVE violation count among balanced assignments is exactly

(N−2)(N−4)/3.

Equality holds precisely at Hamming distance two from some nonconstant affine function (swap one zero and one one). For N≥16, there are exactly N²(N−1)/2 attaining assignments, because distinct nonconstant affine functions are distance at least N/2 and their radius-two balls are disjoint. At N=8 all 56 balanced nonaffine assignments attain the minimum 8. N=4 has no balanced nonaffine assignment.

Proof. Put g(x)=(-1)^f(x), and use normalized Walsh coefficients ĝ(t)=E_x g(x)(-1)^(t·x). Orthogonality gives the parallelogram identity E_{x,a,b}g(x)g(x+a)g(x+b)g(x+a+b)=Σ_t ĝ(t)^4. Degenerate a,b give product+1; each genuine affine plane is represented 24 times by ordered x,a,b. The number of violated planes is therefore

V(f)=N³/48 · (1−Σ_t ĝ(t)^4).

A balanced nonaffine f is at an even positive Hamming distance from every balanced affine function. If its nearest affine distance is two, the sign changes at two points; directly, the Fourier fourth-moment is (1−4/N)^4+(N/2−1)(4/N)^4 (one leading coefficient and N/2−1 off-leading coefficients of absolute value 4/N). Equivalently count planes containing exactly one of the two flipped points: 2[(N−1)(N−2)/6−(N−2)/2]=(N−2)(N−4)/3. If instead the nearest affine distance is ≥4, every |ĝ(t)|≤1−8/N (including ĝ(0)=0 by balance), so Σĝ^4≤(1−8/N)^2Σĝ²=(1−8/N)^2 by Parseval. For N≥8 this is strictly below (1−4/N)^4 because their difference equals 32/N²−256/N³+256/N⁴>0. Hence all other assignments have strictly more violations. This proves the extremal classification and its count.

Complete independent balanced-word enumeration: at N=8 there are 14 planes, 14 balanced affine words, min positive 8 attained 56 times; at N=16 there are 140 planes, 30 zero words, min positive56 attained 1920 times. The normalized gap shrinks as N grows, so this is not a constant hardness-gap construction.

## Archive and peer synthesis
- [July Fibonacci boxes/Farey/K4-matching Pythagorean synthesis](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac): the four labels have three perfect matching axes, while the current parity gadget prices their six pair cuts and isolates a single quartet parity bit.
- [October session57 fixed-plane affine frame classification](https://github.com/eliottcassidy2000/math/commit/44f15df8c4a24e5624d399862c0cdb1769b2cbb1): old finite-field frames need explicit pair-sum and line-factor conditions. The present binary affine planes deliver an exact pair-balanced design; unlike a generic frame census their full four-point parities characterize affine functions.
- [July THM-1382 nested cut/cycle map-graph moves](https://github.com/eliottcassidy2000/math/commit/f8b5054061a30ecf1292a13b7133dbb025dd0dc6): pair cuts live in a star-generated space, and unaccounted cycle parity is invisible to generic edge counts. The sharp quota concavification adds exactly a controlled parity cost instead of identifying cut and cycle invariants.
- Weil's latest exact cycle-inner-product communication budgets depend on the bicycle dimension of K5, K3,3 and rook graphs. The new pair-balanced quota preserves a different named carrier, four-point affine-plane parity, and the Fourier proof computes its sharp positive balanced violation count. Neither carrier alone proves Chan–Pak or Erdős 151.
