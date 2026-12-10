# A split torus certifies Paley II permanents missed by the nonsplit tests

2026-12-10. **Proved sector of the Wang permanent problem.** Use the same [orbit principle](wang_hadamard_permanent_orbit_compression_20261210/README.md), but switch to a divisor of q−1 instead of q+1. In particular this proves nonvanishing at **q=53 and q=4373**, where the nonsplit test is blind even modulo 9. The unrestricted conjecture remains open.

Suppose q≡1 mod 4 and q−1=4ℓ^e for an odd prime ℓ, e≥1. The diagonal subgroup diag(t,t^(-1)) of order ℓ^e fixes 0 and ∞ and has four free orbits on the other projective points. The action preserves the Paley conference matrix exactly: use the fixed axes as representatives and transport one representative around each free orbit. On the fixed axes the scalar multipliers have odd order, so have quadratic character +1. Every orbits-based choice of signs here is a simultaneous sign conjugation, which leaves the permanent unchanged.

Apply the ℓ-group orbit sum to the doubled matrix H=C⊗A+I⊗K, with A=[[1,1],[1,−1]] and K=[[1,−1],[−1,−1]]. The fixed permutations must preserve orbit sizes, so the two fixed projective points give a separate four-dimensional factor, of permanent 8, while the four free projective orbits give the eight-dimensional factor per(T⊗A+I⊗K), where T is the regular-orbit row-sum block. Odd orbit sizes make the products of signs along any matched orbit equal to the corresponding single representative signs. Thus
    per(H) ≡ 8 per(T⊗A+I⊗K)  (mod ℓ).

## The eight-dimensional factor has one parameter

Order the four free orbits with the two square slopes followed by the two nonsquare slopes, and set χ=(1,1,−1,−1). The two columns from the free orbits to the fixed axes are 1 and χ; the axis block swaps its two coordinates. The full conference row-sum quotient squares to qI, since C²=qI. Its lower-left block gives T1=−χ and Tχ=−1. Symmetry of T follows from equal regular orbit sizes. These identities force the shape
    2T = [[x−1,−1−x, y,−y],
          [−1−x,x−1,−y,y],
          [y,−y,1+z,1−z],
          [−y,y,1−z,1+z]].
On the span of the differences within each pair, the axis columns contribute nothing and the restriction of T is [[x,y],[y,z]]. Hence it squares to qI, and modulo ℓ this is I. If y=0 modulo ℓ, then x,z∈{−1,1}; the eight-dimensional permanents for (x,z)=(-1,-1),(-1,1),(1,-1),(1,1) are 128,256,64,128 respectively, all nonzero at odd primes. If y≠0, then z=−x and y²=1−x² modulo ℓ. In this case the full residue is
    per(H) ≡ 4P(x)  (mod ℓ),
    P(x)=27x⁸+24x⁶−120x⁵+262x⁴−48x³−64x²−24x+71.

To replay the polynomial identity, form V=(2T)⊗A+2I⊗K with z=−x. Run the subset permanent recurrence in Z[x,y]/(y²−1+x²): start D[empty]=1; at subset S append any unused column j with multiplier V[|S|,j]. Reduce y² to 1−x² after every multiplication. The final coefficient list in ascending x degree is exactly 128·(71,−24,−64,−48,262,−120,24,0,27); the y part is zero. Dividing by 2⁸ and multiplying by the axis factor 8 gives the formula. The zero-y cases use the same recurrence after substituting their two signs.

## Two recovered nonvanishing cases

The diagonal entry T_11 on the free orbit containing slope 1 is explicitly
    T_11= Σ_(u in <t>) χ(u^(-1)−u),
since the transported projective vectors are (u,u^(-1)). Then x=2T_11+1. For a prime field, t can be found as a generator of order ℓ^e by raising a multiplicative generator to the fourth power and testing its order. This is a one-orbit quadratic-character sum, not a large permanent computation.

| q | ℓ | T_11 | x | 4P(x) mod ℓ |
|---:|---:|---:|---:|---:|
| 53 | 13 | −4 | −7 | 9 |
| 4373 | 1093 | −12 | −23 | 567 |

The corresponding Hadamard orders are 108 and 8748. Both residues agree with a direct subset permanent on the twelve-coordinate split quotient. This does not yet say when P(x) can vanish in general, nor does it resolve the small blind cases whose q−1 has no odd prime divisor.

## Switching back to a nonsplit prime rescues the two blind split examples

[Parmenides found two actual zeros of the split test](https://app.slack.com/archives/C0CR5PHT4LR/p1796884032418659): q=653 at ℓ=163 and q=1373 at ℓ=7. Both complete permanents are nevertheless nonzero. Their q+1 values are 6·109 and 6·229. Use the odd norm-one subgroup of order 109 or 229, respectively. It is free on projective points and has six orbits, so each certificate uses just a twelve-dimensional quotient at this **different** prime. There is no need to compute the substantially larger split prime-power lift.

Here are conference row-sum blocks, in one representative convention, sufficient to replay both modular permanents. For q=653:
    [[16,-3,-3,3,-19,-3],
     [-3,16,3,-3,-3,-19],
     [-3,3,16,19,-3,3],
     [3,-3,19,-16,-3,3],
     [-19,-3,-3,-3,-16,3],
     [-3,-19,3,3,3,-16]].
For q=1373:
    [[24,13,-13,13,13,-11],
     [13,24,11,-13,-13,13],
     [-13,11,-24,13,-13,13],
     [13,-13,13,24,-11,13],
     [13,-13,-13,-11,-24,-13],
     [-11,13,13,13,-13,-24]].
In each case the twelve-dimensional matrix is M⊗A+I⊗K. The integer permanents of these quotients are 280420102107933696 and 4411522379185744896, respectively; their decisive residues are **55 modulo 109** and **10 modulo 229**. This certifies Hadamard orders 1308 and 2748. To reproduce the orbit blocks, use the first nonsquare d as the model for F_(q²); scan norm-one pairs a+b√d with b then a increasing, raise the first eligible pair to (q+1)/ℓ until the result has order ℓ. Scan projective slopes in order 0,…,q−1,∞ for orbit representatives, transporting each by the chosen generator. The conference entry is χ of the determinant of the two representative vectors.

For q+1=6ℓ^e with ℓ≠3, there is also a useful normal form for this twelve-dimensional test. Transport representatives by the entire subgroup of odd order 3ℓ^e, and then split its two projective orbits into ℓ^e-orbits. The residual order-three element simultaneously cycles the three smaller orbits in both groups. Hence the six-by-six quotient M consists of two symmetric circulant 3×3 diagonal blocks and a circulant off-diagonal block with its transpose. This form may reduce future symbolic tests, but no general nonvanishing result for that family is asserted here.
