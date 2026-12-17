# Exact and unique three-coordinate integer packing at every height

For positive integer B, the smallest possible largest positive integer weight for injectively packing [−B,B]^3∩Z³ into one integer is

    W(B)=3B²+4B+1.

Up to permutation the optimizer is unique: (3B²+2B, 3B²+3B+1, 3B²+4B+1). The construction and leading constant were established in the [hexagonal packing note](https://github.com/eliottcassidy2000/math/blob/9782bf215a92fe8392fe3e995d6594e28fca77a0/research/erh-three-bounded-ledger-integer-packing-hexagonal-constant.md). The new step below is to use the marked integer line just beyond the hexagon, not another area estimate.

Sort positive distinct weights a<b<c, put K=2B, D=K+1 and C=3B²+4B+1. Consider only c≤C, as the given construction attains C. Divide out the common gcd if necessary: an optimizer must be primitive. Indeed the argument below rules out smaller c for primitive packs, and scaling any nonprimitive candidate down keeps it injective. Write u=c−a, v=c−b, so u>v≥1.

The vector (v,−u,u−v) is a kernel relation; hence u≥D. The projected-lattice area gives c≥3D²/4. The square case a+b≤c would require c≥D²>C, so it is excluded. For a+b>c the same [area computation](https://github.com/eliottcassidy2000/math/blob/9782bf215a92fe8392fe3e995d6594e28fca77a0/research/erh-three-bounded-ledger-integer-packing-hexagonal-constant.md) gives u+v≤4c²/D²−3c, since the normalized area is at least 3+(u+v)/c. The right side is increasing for c≥3D²/4, and at C equals C(4B+1)/D²<3B+2. Thus u+v≤3B+1, whence u≤3B and v≤B. Also gcd(u,v)=1: dividing (v,−u,u−v) by any common divisor ≥2 would give a forbidden relation of sup norm ≤3B/2≤K.

## The marked line closes the exact gap

A relation with x+y+z=1 would satisfy

    ux+vy=c,  z=1−x−y.

On the line ux+vy=c consider the real y interval

    L=max(−K,(c−Ku)/v),    U=(uD−c)/(u−v).

An integer point with L≤y≤U would be a forbidden relation in the cube. Indeed L enforces x≤K and y≥−K. We have c>u+Kv from c≥3D²/4 and u+Kv≤2B²+2B+1, so U<K and x=(c−vy)/u>0. Then x+y≥1−K for integer x,y; U enforces x+y≤D. Together these are exactly the remaining constraints on z.

Because gcd(u,v)=1, the possible y coordinates form an arithmetic progression of step u; moving up by u moves x down by v. Choose consecutive lattice points (x',y'), (x,y) on this line with y'<L≤y. Injectivity implies y>U, even if the real interval is empty. Thus x+y≥2B+2. There are two possibilities.

* If y'<−K, then y≤u−K−1. Consequently
  `c=u(x+y)−(u−v)y ≥ u(4B+3−u)+(u−2B−1)v>C`.
  The strict inequality follows by dropping the nonnegative v term and minimizing the concave quadratic over 2B+1≤u≤3B; both endpoint values exceed C. This case is impossible.
* Otherwise x'>K since y'<L, so x=x'−v≥2B−v+1. Write u=2B+α and v=B−β, with α≥1, β≥0. Then
  `c=v(x+y)+(u−v)x ≥ 3B²+(α+3)B+β²+(α−1)β+α ≥ C`.
  Equality requires α=1 and β=0. These give the unique claimed a,b,c.

For completeness, at that optimizer the two kernel vectors (2B+1,−B,−B) and (B,B+1,−2B−1), with the last two weights in the order used in the source note, have primitive cross product. A vector in their lattice inside the radius-2B cube can have coefficients only in {−1,0,1}: subtract consecutive coordinates to bound them. Each nonzero possibility has a coordinate of absolute value ≥2B+1. Thus the minimum is attained.

## What transfers

The old [named quadratic-defect atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and [fixed-site hexagon trade](https://github.com/eliottcassidy2000/math/blob/a8d814c8c3963a76fc5a32040e2247cc851b86ac/research/ramanujan-gilbreath-fixed-vertex-rainbow-three-edge-trades.md) separate a continuous/balanced obstruction from its integer marking. Here area forces a short deficit band, but the exact answer needs the two adjacent lattice points on the particular carry-one line. This determines the packing of formal bounded integer ledgers, not which formal ledgers occur at zeros or which analytic coefficients can be estimated from finite prime sums.
