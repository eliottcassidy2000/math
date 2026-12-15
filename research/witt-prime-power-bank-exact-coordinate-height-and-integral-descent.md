# Prime-power return banks: exact height at each invisible ghost

**Status: PROVED for signed integer necklaces (the additive model of big Witt vectors over the integers).** Not positive MC3, a reconstruction of absolute shtuka, or a Project 11 height bound.

The [prime-square ghost obstruction](https://github.com/eliottcassidy2000/math/blob/6b6d8e92fb5e5e546e5c8726e3ccb0bc76a98949/research/witt-all-prime-square-returns-hide-any-squarefree-ghost.md) supplies counterexamples. Here is a converse and an exact finite height formula, for independently chosen prime powers, using the [signed MC3 common-return comparison](https://github.com/eliottcassidy2000/math/blob/04523985285c3dc5f4eadba05695633940a05fa3/research/mc3-all-anchors-signed-gluing-by-lcm-projectors.md). MC3 here means the cycle-semiring problem in [the source paper](https://arxiv.org/abs/2504.11943), not Max-3-Cut.

Write G(n)=sum_(d|n) d a_d for integer signed cycle counts a_d. The ghost test is G(n)=G(n/p) mod p^v_p(n) for p|n. Conversely use Mobius inversion for n a_n: pair divisors with p-exponent v_p(n) and v_p(n)-1 to get divisibility by each full prime power in n. Frobenius F_a reads G(an). See also [Hesselholt's Witt notes](https://math.mit.edu/~larsh/papers/s03/wittsurvey.pdf), Dwork congruences. Allow all integer coefficient sequences, not only finite-support cycles.

## Exact finite height

Take any finite prime set S with one report at p^k(p), k(p)>=1, per prime. Assume a signed integer lift exists. A visible index n is fixed by a report. At an invisible index n, write e_p=v_p(n)<k(p). Define b_p(n)=G(n p^(k(p)-e_p)), a visible value, and h_p=p^(e_p+1). The fiber of possible G(n) across all integral lifts is exactly

    {x in Z : x = b_p(n) mod h_p for every p in S} = r+MZ,
    M = product_(p in S) h_p.

The congruence comes from walking down the p-tower: the final edge is taken modulo h_p, all prior edges modulo multiples of h_p. It is sharp: for each p the signed cycle combination C_(h_p)-h_p C_1 vanishes under F_(p^k(p)), since h_p divides that anchor and both terms map to h_p C_1 before subtraction. Multiply these combinations over p in the necklace ring (ghosts multiply pointwise). The product has ghost zero at every observed index and ghost +/-M at n, because each h_p does not divide n. Add any integer multiple to one lift. Thus the least absolute height at n is min(r,M-r) for 0<=r<M. No simultaneous independent adjustment of the different n is asserted.

Example: anchors 4 and 9, n=6, have M=36, not 6. The direction C_36-9 C_4-4 C_9+36 C_1 vanishes in both reports and changes G(6) by 36. At n=1 the same bank has M=6. Computing a coordinate minimum is only CRT, not searching for a bounded simultaneous positive lift.

## Exact infinite descent test

Now take one anchor p^k(p) for **every** prime p, with every finite subfamily integrally liftable. On visible indices keep the common reported G(n). Fix an exhausting increasing sequence of finite prime sets. Then the full integral lift exists iff, for every invisible n separately, its least absolute ghost height for the finite banks stays bounded as the bank grows. The bound may depend on n without any common growth requirement, and the minimizing finite lifts for different n need not coincide. The full integral lift, if it exists, is unique.

Necessity follows by restriction. For sufficiency, the finite CRT sets for an invisible n are nested, so bounded minima give a common integer in them. It is unique as M tends to infinity. Use it for G(n). To check the ghost edge n/p -> n (p|n), there are three cases.
- If both ends are visible, finite solvability of the at most two relevant reports pins the congruence.
- If n is visible and n/p is not, its p exponent must be exactly k(p): visibility at a different prime would also make n/p visible. The forced residue for n/p is the visible G(n) mod p^k(p).
- If n is invisible, both endpoints read the same p-coordinate n p^(k(p)-v_p(n)). The lower endpoint uses modulus p^v_p(n), which divides the upper endpoint modulus. Hence their new integer ghosts agree at the required precision.

The integer ghost test now gives the common signed necklace. This explicitly checks compatibility of the separately bounded coordinates. It is not a generic inference from coordinatewise bounded minima.

## Hostile examples and application boundary

For the prime (rather than prime-power) bank only n=1 is invisible. For all prime squares every squarefree n is invisible. More generally take ANY invisible s: set all smaller ghosts to zero, choose at s the profinite value -1/2 away from primes dividing 2s and zero at those primes, then choose later ghosts as least nonnegative integer solutions of the incoming prime-power congruences. The incoming congruences at s hold even if s is not squarefree. Every visible ghost is integral, as is each reported necklace (Mobius inversion, or the integral ghost test). Each report lifts integrally by the least-length section from the signed MC3 calculation: the requisite bucket divisibility holds first over the profinite integers and hence over the integers. The reports agree at their LCM overlaps from the single profinite lift, so the finite signed LCM gluing construction applies. Those projectors extend to infinite sequences: in each output bucket only finitely many source lengths can collapse into it. But for infinitely many q outside 2s the forced q-residue of G(s) is -1/2, so no integer works. Each other hidden coordinate's residue class is represented by its ordinary G(n). Merely verifying all the other ghost bounds, even infinitely many of them, does not replace this one.

Sharp height blowup at any such s: for a finite set of odd q not dividing s, M is odd and the class is 2x=-1 mod M, so its exact minimum is (M-1)/2. This failure is archimedean, not missing a local prime congruence. A modulus reported through an extra power need not give a higher digit at the hidden coordinate, but can create new invisible coordinates. The [sum/product CRT frieze](https://github.com/eliottcassidy2000/translations/blob/99551dd1eaa6dab6796ef8fff195a1be7765e343/absolute-shtuka/frieze-trace-to-marked-crt-eigenvalue-rails.md) permits two local rail orientations and must mark the choice; this ghost model instead has a unique local residue and can fail solely because there is no bounded integer representative. For Project 11 this suggests an audit, not a theorem: identify the named missing coordinates and the edges that make *individual* height bounds jointly sufficient before trying to prove those bounds. In Gilbreath the already archived [anchored prime-chart obstruction](https://github.com/eliottcassidy2000/translations/blob/main/gilbreath/anchored-prime-chart-to-profinite-versus-height-obstruction.md) lacks the analogous true-successor edge. Neither bridge supplies that missing relation.

Finite replay (17,520 cases): for p=2,3,5,7, all k=1,2,3, and each n<=420 avoiding the four anchors, expand the signed product. Check that its n-ghost is +/-M and that its ghosts at p^k j vanish for j=1,...,24 for each of the four charts. The proofs do not rely on these finite cutoffs.
