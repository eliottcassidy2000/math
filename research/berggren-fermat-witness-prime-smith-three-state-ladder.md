# The Fermat witness prime also reads a three-state tetrahedral ladder

Combine the [independent orientation squareclasses](berggren-fermat-spine-independent-orientation-squareclasses.md) with the [literal tetrahedral Smith factors](berggren-tetrahedron-smith-finite-projective-three-to-five.md). Write t_j=2^(2^j), and for j≥1 choose a prime p dividing F_(j+1)=t_(j+1)+1 with (3/p)=−1 as in the orientation proof. Put e=v_p(F_(j+1)). Use n=1 and m=t_k on the whole spine. Then the p-adic Smith valuations of the half-edge lattice are exactly

    k=j       (0,0,0)
    k=j+1     (0,0,e)
    k≥j+2     (0,e,e).

Indeed the factors are 1,2(t−1),2t(t−1)(t+1). At k=j the slope has order four mod p and no factor vanishes. At the next rung only t+1 vanishes, to order e by definition. At k=j+2, t−1=(t_(j+1)−1)(t_(j+1)+1) has valuation e, and each later squaring preserves e because t+1 is then a unit. This upgrades the mod-p ranks 3,2,1 to an exact integral-precision statement. In particular the determinant valuation sequence is 0,e,2e and then stays at 2e. The single normalized orientation symbol sees only the first transition, because 3Q is a nonsquare at k=j and a square at both subsequent states. The same witness works if the next Fermat number is composite, with e referring only to the chosen prime factor.

The distinct [adjacent resultant certificate](berggren-fermat-spine-no-adjacent-twist-repeat.md) uses the mod-7 two-cycle, not a fixed chart. This three-state comparison concerns the marked arithmetic lattice, not the primality of the Fermat number or a change of rank of the orientation elliptic curve.
