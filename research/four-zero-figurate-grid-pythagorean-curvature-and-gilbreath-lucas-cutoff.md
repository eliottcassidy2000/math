# Four zeros, Pythagorean curvature, and a sharp Gilbreath wheel cutoff

**Archive route.** The [May simplex/cuboid entry](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/07-reflections/eureka-zeckendorf-simplex-cuboid.md) makes triangular numbers edge counts. The [July figurate axes](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/03-artifacts/drafts/vandermonde-tail-polygonal-polyhedral-2026-07-15-S313.md) distinguish new simplex rank from new polygon side. The [September Pascal edge trace](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/05-knowledge/results/forest_20260926_gilbreath.md) and [October two-sphere transfer](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/05-knowledge/results/collatz_rational_approximants_riemann_sphere_20261013.md) keep track of what the projections forget. The [December prime wheel](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/05-knowledge/results/kaczynski_gilbreath_modular_wheel_maximum_drop_20261212.md) supplies the arithmetic guard. The attached primary source, [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1), gives a random-model theorem plus a deterministic inverse criterion, not the asserted prime result.

## 1. A literal two-axis geometry, and the half-step that produces 3–4–5

Put T_n=n(n+1)/2 and F(i,j)=T_(i−1)−T_(j−1)=(i+j−1)(i−j)/2. At (0,0),(1,0),(0,1),(1,1) the two factors are respectively (−1,0),(0,1/2),(0,−1/2),(1,0). Fixing either index to 0 or 1 gives the two positive or two negative triangular traces. In the paper's null coordinates, a cone with left and right indices l,r has midpoint x=(l+r)/2 and depth d=r−l. The same value F(r+1,l+1)=d(x+1/2) is exactly the sum l+1+⋯+r, the integer integral of a linear ramp on the cone's base. This describes the actual midpoint and the half-rate diagonal without identifying the signed integral with the nonlinear apex.

There are **three** useful quadratic charts: F, the mixed product ij, and T_(i−1)+T_(j−1). Along an affine line of velocity (u,v), their signed second differences are respectively
`(u²−v², 2uv, u²+v²)`.
They form a Pythagorean triple before a single absolute value is taken. The half-grid velocity (3/2,1/2) gives (2,3/2,5/2), which doubles to (4,3,5). At the particular base point (0,−1),
`F(3t/2, t/2−1)=t²−1`.
Add one if a nonnegative seed is desired. Adjacent absolute differences of t² are |2t+1|; the next row is all **2** except for one **0** at t=−1. The next row is two adjacent 2s in zeros, and every subsequent row is exactly twice a shifted Pascal row modulo two. Thus the half-step construction actually produces the proposed one-zero-in-twos tape.

More generally, for a quadratic line reading with signed first difference At+B, A>0, put r=B mod A between 0 and A−1. Unless r=0, there is exactly one adjacent pair straddling zero: the second absolute row is constantly A except for one value |A−2r|. Its deficit is 2 min(r,A−r); the next row consists of adjacent copies of that deficit and its future is binary Pascal transport at that amplitude. If r=0 the second row is uniformly A and the third row vanishes. On an integral line velocity the plateau A=u²−v² cannot equal 2 (squares mod four); a half-step is essential for this exact tape in the diagonal geometry.

## 2. Sharp one-zero survival at a prime wheel

In the paper's normalized gaps, an integer letter x represents actual gap 2(x+1). Consider a finite prime-derived seed drawn from {0,d} with primes all above 3. If d≡0 mod 3, both movements have the same nonzero increment modulo 3, so at most one gap fits. If d≡1 mod 3, the symbols must alternate and their second difference is zero. If d≡2 mod 3, the plateau step 2(d+1) is zero mod 3 while the exceptional 2-step has a fixed direction between the two nonzero residue classes. Hence there is **at most one zero**. This last case makes the tile's one-zero tape an actual reduction of the depth-zero arithmetic obstruction.

Write it as d^L,0,d^R. Its positive-depth apex is d exactly when binom(L+R,L) is odd, or equivalently L and R have no common set bit. Now pick an odd prime ℓ not dividing a=d+1, and assume the primes in the block exceed ℓ. Put c=a⁻¹ mod ℓ, 1≤c≤ℓ−1. After dividing residues by 2a, the trajectory modulo ℓ consists of L steps +1, a jump +c, and R steps +1. All residues must lie in {1,…,ℓ−1}. When c=1 this is a single no-wrap run, so the maximum positive depth is ℓ−3. When c≥2 the exact feasible region is
`L,R≤ℓ−2,   L+R≤2ℓ−2−c.`
To see it, let y be the residue just before the jump, z just after. The first segment forces y≥L+1, the second forces z≤ℓ−1−R, with 1≤y,z≤ℓ−1. In the wrapping case z=y+c−ℓ, so the displayed inequalities are necessary and sufficient. The nonwrapping case has a smaller sum and adds no extra feasible (L,R).

Let B=2^(floor(log₂(ℓ−2))+1)−1. Nonoverlapping binary supports with L,R≤ℓ−2 have sum at most B, and every smaller nonnegative sum is possible (put the leading bit on one side, and the remaining bits on the other). Therefore the sharp **survival depth** for the 3×ℓ wheel and c≥2 is
`min(B, 2ℓ−2−c).`
The admissible modulo 3 and ℓ initial residues combine by CRT, proving wheel-sharpness, not unrestricted prime realizability. This is a sharper endpoint test on a single zero than bounding each long plateau separately.

For the literal 0/2 tape take a=3 and ℓ=5, so c=2 and B=3. Thus its apex **cannot remain 2 beyond depth three** if the input gaps come from primes above five. Depth three is realized locally by the consecutive primes 47,53,59,61,67, giving the normalized word (2,2,0,2). This is a local interior apex, not the left edge starting at 2. The obstruction removed here lives at depth zero; it does not forbid a long {0,2} block formed at a positive depth, which is needed in the [deterministic criterion](https://arxiv.org/html/2607.08712v1#S1.SS4).

## 3. Currying and the two distinct procedural axes

The curried grid reads i↦(j↦F(i,j)); fixing either site gives a quadratic map of the Riemann sphere. In the diagonal factors U=i+j−1, V=(i−j)/2, the bivariate rational map is the multiplication map on P¹×P¹. It has indeterminacy exactly at (0,∞) and (∞,0): along U=t,V=c/t all possible finite c are approached. Fixing an affine coordinate before compactifying does not remove the need to tell which boundary limit was taken globally. This is the same type of information-loss check as the October rational transfer, not its same divisor.

For a procedural enumeration, seed the order-d Newton register by the unit vector e_d and update C_j←C_j+C_(j+1) in increasing j, leaving C_d fixed. After n steps C_j=binom(n,d−j), by Pascal, so the register outputs the d-simplex count. This is a cumulative-sum update. Instead a new polygon side adds a triangular wedge: for P_s(n)=n+(s−2)binom(n,2), P_(s+1)−P_s=binom(n,2) and Δ²P_s=s−2. This is a *different* update keeping quadratic degree. The two meet at P_3(n)=T_n and shifted binom(n,2). In interval coordinates these become binom(r,d)−binom(l,d) and P_s(r)−P_s(l), so retaining both endpoints keeps the axes distinct. The rank update uses integer counters; only the reduction modulo a fixed modulus is finite-state. For the binary difference wave on {0,a}, the exact local rule is XOR on adjacent sites in a moving frame. Neither it nor merely keeping a boundary function proves universality of this tape or solves Gilbreath.

## Sanity check

```js
const D=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
let a=Array.from({length:13},(_,i)=>(i-6)**2);
a=D(D(a));
if(a.join()!=="2,2,2,2,2,0,2,2,2,2,2")throw Error("half-grid pulse");
let b=[2,2,0,2];while(b.length>1)b=D(b);
if(b[0]!==2)throw Error("actual prime-gap subcone");
for(let ell of [3,5,7,11,13,17,19,23,29,31])for(let c=1;c<ell;c++){
 let best=0;
 for(let L=0;L<=ell-2;L++)for(let R=0;R<=ell-2;R++)if(!(L&R)){
   for(let s=1;s+L<ell;s++){
      const y=(s+L+c)%ell;
      if(y>0&&y+R<ell)best=Math.max(best,L+R);
   }
 }
 const B=2**(1+Math.floor(Math.log2(ell-2)))-1;
 if(best!==(c===1?ell-3:Math.min(B,2*ell-2-c)))throw Error("wheel");
}
```
