# Hardy dedicated 000141: primary holonomy denominator factorization

Source [000141 simple tractable CSP algorithm](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000141-simple-tractable-csp-algorithm). Read introduction, signed-table examples (including base-field blindness), survivor/conditioning mechanism, subgroup descent and affine p-group construction. Formal build and the general algebraic reduction not independently rerun. Riemann's 141 permutation-holonomy theorem and Gauss's level-three result motivate the following exact finite affine refinement.

## 1. Integer mass ideal in a simple affine transport network

Use a connected simple graph with one direction per edge; along it impose y=g(x) for an affine bijection of a fixed finite abelian group A, with each g of the form x -> Lx+b. Gauge a spanning tree to the identity by affine changes of coordinates. Remaining edges generate finite affine holonomy H. A genuine assignment exists iff H fixes a point of A.

Let signed **level-two** tables be integer unary and binary marginals, with common total mass M, pair supports respecting all actual edge relations, and consistent marginals. At a tree gauge, unary mass is the same on every vertex; it is invariant under H. Conversely any invariant unary weights uniquely define all constrained pair tables. An unconstrained pair can use *any* integer coupling with the prescribed row/column sums of common total M, e.g. choose fixed row/column and place the remaining row sums in that column, remaining column sums in that row, and use their residual in the corner. No division or positivity is necessary.

Thus possible totals are exactly d Z, where
d=gcd{|O|: O is an H-orbit on A}.
This is the exact minimal common denominator of a normalized rational level-two bank (scale integer bank of mass d by 1/d). Using the corner coupling is important: multiplying marginals would introduce an unnecessary squared denominator. Over any commutative coefficient ring R the criterion is dR=R. This assumes no parallel edge imposing additional relations on the same pair; subdividing to a simple transport network can represent arbitrary named holonomy generators.

## 2. Exact factorization by primary coordinates, even for coupled holonomies

Write A as product over its primary groups A_p. Every affine automorphism preserves this decomposition; let H_p be the action of H on A_p, possibly strongly coupled across p. Define d_p as gcd of H_p-orbit sizes on A_p. **Then d = product_p d_p, and each d_p is a power of p.**

Proof. Since orbits partition A_p, d_p divides |A_p|. For any Sylow p-subgroup P of H, we have
v_p(d) = min_x log_p |P x|.
Indeed the p-part of each H-orbit size is the index of a Sylow p-subgroup of the stabilizer in a Sylow of H; conjugating the point puts that stabilizer Sylow inside the fixed P, where the minimum P-orbit attains it. The same argument on A_p gives v_p(d_p)=min_(x_p) log_p |P x_p|. Projection never enlarges an orbit, so the full minimum is at least this. On the prime-to-p group A_{p'}, the P-action always has a fixed point: take the barycenter of the orbit multiset (sum g(x) over g in P multiplied by the inverse of |P| in the additive group). Affine maps preserve this average. Pair this fixed point with a minimizing x_p, giving full P-orbit exactly the projected orbit. Thus v_p(d)=v_p(d_p). The gcd divides |A|, so multiplying prime slots gives the formula.

Moreover d_p=1 iff H_p has a fixed point: if the gcd is 1, some orbit has size coprime to p, so its group-valued barycenter is fixed; converse is immediate. Therefore **integral normalized signed level-two consistency is equivalent to genuine solvability on all finite abelian affine transports**, even though arbitrary permutation transports (e.g. disjoint 3+5 orbits) are not. More precisely, each bad primary coordinate is detected by exactly its own prime field test: F_p has normalized banks iff p does not divide d. Inverting precisely the bad primes in Z[1/S] suffices for normalized signed gluing but not for actual assignment. This is a finite primary local-global obstruction with explicit denominator height, not absolute-shtuka descent.

The source's affine-field averaging observation extends to relations of arbitrary arity over a finite module on which the coefficient ring acts compatibly (for integer residue weights, the module exponent divides the coefficient modulus): taking the barycenter of actual local affine-coset relations gives a solution directly. The result above is stronger for bijective transport: one *prime-field* test suffices even for an entire higher-exponent primary module, without using a higher-precision barycenter of the tables.

## 3. Arbitrarily high denominators without pure translations

The p-primary denominator exponent r can be arbitrarily high even when H contains no nontrivial pure translation. For r>=2 let V=F_p^r x F_p and let T be multiplication by an element alpha of F_(p^r) not in F_p (using the field as an r-dimensional vector space). For a in F_p^r define
g_a(x,y)=(x+(T+yI)a,y).
Then g_a g_b=g_(a+b), and the linear part of g_a contains the shear y -> ay, so nonzero a gives nonidentity linear part. For any y in F_p, T+yI is invertible: multiplication by alpha+y, a nonzero field element. Thus no nonzero a fixes any point. The group H is elementary abelian of order p^r, acts freely, and its orbit gcd is p^r, with translation subgroup trivial. Its orbits are the p distinct fibres indexed by y. The obstruction is in a common affine matrix pencil, not a simple translation register. For r=1 use (x,y,z)->(x+ay,y,z+a); same conclusion with no pure nontrivial translation.

More generally if U=H intersect translations, identify U with its additive subgroup in A; every H-orbit is a union of full U-cosets. The exact formula d(H,A)=|U| d(H/U,A/U) follows directly from orbit size, so translation height is only the first part of the genuine defect. On the example U=0 but denominator remains p^r.

## 4. Exact replay and archival transport

Randomly generated 1,600 coupled affine actions on F_p^2 x F_q^2 over (p,q)=(2,3),(2,5),(3,5),(3,7), with 1..4 paired generators. Breadth-first orbit census checked d=d_p d_q in every case. General r=2 construction separately replayed all 4,031 pairs (a,y) over p=2,3,5,7,11,13 using irreducible quadratic companions; no nontrivial fixed displacement. Example at p=3, r=2: 27 points in three orbits of 9, exact denominator 9, zero pure translation subgroup. At p=5 dim3: 125 points in five orbits of 25.

Three historical joins: [width45 CRT reflection gluing](https://github.com/eliottcassidy2000/math/commit/12336a24d928fcacb8ccf94d224779fcbe17886f) retains named signs at separate local factors; [prime-power tournament diagonal read](https://github.com/eliottcassidy2000/math/commit/ec7d1aea3ae42386b47fb9b25232dc8d1a993c83) separates finite addresses from global height; [mixed quotient Frobenius cycle obstruction](https://github.com/eliottcassidy2000/math/blob/main/research/project11_actual_mixed_quotient_frobenius_cycle_obstruction.md) highlights coupled local actions, which here nevertheless split exactly on primary gcds. This is a precise signed-table affine holonomy special case, not an unrestricted CSP or Collatz solution.
