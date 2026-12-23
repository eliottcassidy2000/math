# Full direction histories still forget cross-ratios; paired walks recover them

Circular pass 48, directory 000006 (manifest only, source cryptographic methods excluded). Independent finite projective geometry, extending the three-state radial-walk quotient from origin / selected directions / unselected directions to the fully named direction process.

On F_q² choose a set S of r named projective directions. Each step is uniform on zero or a nonzero vector in one of S, total D=1+r(q−1). Observe the direction of the current state (or the state 0) and also *the actual named step direction* (or step 0). All these data, over arbitrarily long histories, still cannot distinguish projective cross-ratios. Indeed:
- step 0 leaves the direction unchanged, one choice;
- from origin, direction d in S has q−1 choices, all landing at d;
- from x≠0 with direction i, step d=i has exactly one choice landing at 0 and q−2 choices landing at i;
- from x≠0 with d≠i, each of the q−1 other directions j not equal to i,d receives exactly one possible step. In the direct sum of i and d the line j determines uniquely the intersection of x+d and j.

Divide all counts by D, including the first line. They do not depend on the actual vector x within its visible direction. Hence strong lumpability holds, even with the named step observer attached. Arbitrary projective-direction permutations mapping S to S' give identical visible process laws, regardless of whether a linear transformation induces such a permutation. This is stronger than equality of radial transition matrices.

**Paired repair.** Keep two initial positions x and λx with x∈i nonzero, and apply the same nonzero step w∈d, i≠d. Let j,k be two further distinct directions. In coordinates i horizontal, d vertical, write j and k as slopes a,b∈F_q*. Both land on prescribed j,k exactly when
   a=bλ and w has vertical coordinate a times the horizontal coordinate of x.
For independent uniform nonzero x,w this event has probability 1/(q−1) when λ=a/b, zero otherwise. Proof is the two slope equations y=a x and y=bλx. The ratio a/b is independent of all diagonal choices of basis vectors on i,d, so it is precisely a four-line cross-ratio in the chosen ordering. By fixing i,d,j, the same paired test recovers every additional marked direction up to projective transformation: normalize a=1, then b=1/λ. The carried scalar relation between positions, not a longer one-position history, is decisive.

At q=7 the four-line frames {∞,0,1,2} and {∞,0,1,3} yield identical single-walker direction histories after label-matching. With horizontal initial line, vertical step, first target slope 1, second target 2 versus 3, take λ=4: first has success 1/6, second 0. Exactly 7,112 checks for q=3,5,7,11,13,17 and every nonzero a,b,λ confirmed the pair formula.

Three archival roots: [four-mark cross-ratio ranks](https://github.com/eliottcassidy2000/math/blob/4e48c0bc42889515cbe46f48572f854b3e1ce929/research/absolute-shtuka-four-mark-cross-ratio-rank-spectrum.md), [exceptional knight torus](https://github.com/eliottcassidy2000/math/blob/4e48c0bc42889515cbe46f48572f854b3e1ce929/01-canon/theorems/THM-4552-exceptional-knight-tori-six-is-a-two-place-product-seven-is-a-paley-torus.md), and [four-corner radial palette reconstruction](https://github.com/eliottcassidy2000/math/commit/3937e1c5494ff1ce97f8a86c1c90d48ea17d337d). The first preserves four named directions, the second keeps product components, and the third and the shared-step test both move from single-position data to joint corner observations. This is a finite geometric observer theorem, not a general shtuka or graph isomorphism criterion.
