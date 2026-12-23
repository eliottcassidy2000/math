# All overlapping product-period triples closed (pass 141)

Directory 000080: operational technology excluded. Independent completion of [cross-plane threshold](https://github.com/eliottcassidy2000/math/commit/efd5117200dacff53b356d7a2f54e3e74be80f32). For ANY pairwise coprime orders 2<=a<b<c, binary tape length multiple abc and chart periods ab,ac,bc, exact first common-period Helly failure is

    T = ceil(c(a+b−2)/2) + kappa + 1[c even],
    kappa=floor(ab/2)−a−b+2.

If a=2 the formula has kappa=0,c odd and was already proved. We now handle all a>=3, so kappa>=1. The extra parity unit at even largest axis is genuine.

## Uniform lower (including previously undominated triples)

Choose centers A in C_ac and B in C_bc within t of W, neither common. In each abc block their quotient by the common c-fiber consists of a list of b column labels and a list of a row labels. Complement per-block so both minority black counts are u<=floor((b−1)/2), v<=floor((a−1)/2), if possible. If on any block they cannot both be made strict minorities (opposite majorities or a tie), their mismatch area delta is >=ceil(ab/2), since delta=[ab−(a−2v)(b−2u)]/2. This costs at least c*ceil(ab/2)/2. It is already greater than target T for a>=3,b>=4,c>b: subtract c(a+b−2)/2 leaves at least c*kappa/2, and c*kappa/2−kappa>1 for c>=5,kappa>=1 except possible equal boundary c5 gives1.5 still >1. Rounding and parity: if c even then a,b odd, ceil(ab/2) adds another c/4 and t0 integral; if c odd ceiling t0 adds <=1/2. Therefore such a block cannot occur at a smaller budget (nor at the parity exclusion point below).

For strict minorities, mismatch area on a block is delta(u,v)=au+bv−2uv, union area U(u,v)=au+bv−uv in each c-slice. Let Delta be sum of deltas over blocks. Because W is binary, total nongeodesic changes outside the center union or deleting inside their intersection is at most t−c Delta/2. The baseline all-zero common word costs wt(W)>t. Thus a positive-majority ab-plane must occur in some block whose (u,v) satisfy

    t >= c Delta/2 + max(0,M−U(u,v)), M=floor(ab/2)+1.

If u,v>=1, replace Delta by delta(u,v) for a lower bound. The resulting function is nondecreasing in each variable on strict minority ranges: increment u increases cost by c(a−2v)/2 and can reduce deficit by at most a−v, with c(a−2v)/2>=a−v (worst at v=floor((a−1)/2)), and similarly increment v costs c(b−2u)/2>=b−u. Therefore minimum at (1,1) gives c(a+b−2)/2+kappa. If only u>=1, B must be nonconstant in another block, costing >=b additional mismatch area. Now lower expression c(au+b)/2+max(0,M−au) is nondecreasing in u and at u=1 strictly exceeds cross value. Symmetric for only v>=1. If u=v=0 in this block, Delta>=a+b−2 by the global pair-seam bound, and deficit M>kappa. This proves universal lower ceil(t0_raw)+kappa.

## Parity obstruction when c even
Here a,b odd. At t=t0+kappa, t0=c(a+b−2)/2 is integer. The preceding monotonic bound is strict except for u=v=1 and all other blocks constant after baseline: u increments are strictly expensive since c>=b+1>a+1; with u=1, v increments are strictly expensive since b>=5. Thus centers necessarily exactly crossing planes in a single block. Positive majority requires all kappa possible nongeodesic edits to be additions into one ab-slice, with no deletions, and all other sites on a true midpoint of A,B. In a geodesic midpoint, if x A-only points and y B-only selected, y−x=c(b−a)/2, so weight W0−t0=2x−c(a−2) is even. Outside common at t=t0+kappa forces W0−t0>=2. But the unique positive-majority ab-slice has exactly floor(ab/2)+1 occupied points and saves only1; every other slice saves0. Thus d(W,C_ab)>=t+1. Contradiction. One extra unit necessary.

## Compatible upper constructions
Use crossing planes with all c shared sites occupied and one chosen c-slice containing the full cross a+b−1. Select A-only x and B-only y with y−x=ceil(c(b−a)/2). If c odd, choose x smallest integer with 2x−c(a−2)>0, then midpoint/near-midpoint W0 has weight ceil(t0_raw)+delta, delta=1 when a odd and2 when a even. Since b> a and c>b, x>=a−1 and y>=b−1, so full chosen cross possible. Add kappa off-cross marks in that slice. When ab odd, saving1 and delta1; when ab even, saving2 and delta<=2. Therefore all three distances <=ceil(t0_raw)+kappa, and common distance is weight (>t). For c even choose x=c(a−2)/2+1, giving midpoint weight t0+2. Add kappa+1 off-cross marks; slice saves3, all distances <=t0+kappa+1, common distance greater. In all cases enough remaining arm sites and off-cross sites exist, and weight <=abc/2 by a>=3,b>=4,c>=5.

Examples 5,7,11:62 (previously undominated); 3,5,8:26, not25; 4,5,7:28; 2,3,5:8. Distinct shared factors now paid exactly, with a new parity unit only on the largest common fiber.

## Atlas roots
- [Axis-aware paired cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/axis-aware-lie-audit-on-paired-cut-codes.md): name which axis's defect is present.
- [Second CRT blind support](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-margin-blind-second-support-and-parity-gap.md): even parity can alter the smallest actual support.
- [BSD confluent intersection support](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-synthetic-intersections-confluent-gluing-and-jet-support.md): keep shared section geometry plus higher-order marks.

The three-product divisor triangle is now an exact gluing law, not a sum of independent pair prices. The final parity unit echoes Shannon's marked eight-clause structure (another finite saturation where only certain realized local supports are possible), not an assertion of BSD or Gilbreath.
