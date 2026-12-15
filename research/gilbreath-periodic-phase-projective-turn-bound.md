# Projective turns sharpen the mixed q-periodic Gilbreath bound

Under the hypotheses of the [phase-turn bound](https://github.com/eliottcassidy2000/math/blob/6ed2c81f7364de9b8feb41f52bd8106b99be0246/research/gilbreath-mixed-periodic-sign-phase-turn-bound.md), improve q−5 <= 16n²+6n to **q <= 3n²+O(n)**, uniformly in the sign template. Accordingly the number of input primes is at most

    q² − q^(3/2)/sqrt(3) + O(q).

This assumes strict signs extending to a mixed period of length q and a fixed nonzero first-fold residue mod q. It does not control arbitrary signs or supply a uniform Gilbreath run bound.

## Turn directions, not signed triples

The normalized prime residues satisfy Δ²r_j=σ_j, with σ_j=±1. Write r_(j+kq)=D_j+A_j k, A_j=B+Cj, C=sum σ_j over a period. C is nonzero mod q since the period is mixed. For each nonexceptional phase j let k_j be its zero-block index in [0,q−1]. If t is the number of residues before the first zero, all k_j lie in an interval of width n=q−1−floor(t/q). Assume 2n<q, otherwise the bound is immediate. Across a legal triple of phases put a=k_(j+1)−k_j, b=k_(j+2)−k_(j+1), and s=−σ_j/(2C). Then

    (A_j/(2C))(b−a)=s−b.

Here |a|, |b| and |a+b| are at most n, the last because the first and third indices lie in the same interval. There are at least q−5 legal triples, since the exceptional phase invalidates at most three.

If a≠b, the signed triples (a,b,s) and (−a,−b,−s) give the same phase. Thus the count of turns is at most the number of off-diagonal integer points in the hexagon |a|,|b|,|a+b|<=n, namely

    U = 3n²+3n−2 floor(n/2).

For a second bound, let D be the positive least absolute representative of either of the two target increments s. When D<=n, the phase of a turn depends only on the projective direction of (s−a,s−b), and after a simultaneous sign reversal both coordinates have absolute value at most N=n+D. Replacing a vector by its primitive direction preserves its phase: the gcd of its coordinates is <q and invertible mod q. To upper-bound the number of primitive directions, simply discard vectors having both coordinates even or both divisible by 3 and identify opposite vectors. If F_k=(2 floor(N/k)+1)^2, the turn count is bounded by

    min(U,(F_1−F_2−F_3+F_6)/2)
      <= min(U,(4/3)N²+O(N)).

## Cost of straight stretches

A straight triple must have a=b=s=±D as integers and is impossible if D>n. Except for at most two straight runs beginning at the left ends of the phase segments, each maximal straight run starts immediately after a turn into b=±D. At that turn s cannot equal b, because then A_j=0. Thus s=−b. Moreover the reflected entry turns (a,D,−D) and (−a,−D,D) cannot both occur: they pin the same j. Charge each entry to its incoming a after reflecting to b=D. If a<=0, the straight run has length at most floor(n/D). If a>0, its length is at most floor((n−a)/D), since the preceding increment and the whole straight run fit in the interval. Including the two initial runs gives the bound

    V = (n+3) floor(n/D) + sum_(a=1..n) floor((n−a)/D)
      <= (3n²+5n)/(2D).

For D>n take V=0 and use U. For n/20<D<=n use U and V=O(n). For 1<=D<=n/20 use N<=21n/20 and V<=1.5n²+O(n). The coefficient is then at most (4/3)(21/20)^2+1.5=2.97. These cases give q−5<=3n²+O(n). Finally t<q²−qn. Inverting the bound on n proves the claim.

The finite replay for q=3,5,7,11,13 checks the exact inequalities separately for turns and straight triples. The longest nonzero prefixes are 7,18,35,82,112 as in the original note. There were respectively 18,110,256,866,1388 template/seed cases with 2n<q, the range where the counting argument is needed. To replay, compute each zero index as the least nonnegative representative of −D_j/A_j, omit triples containing A_j=0, and compare the counts with U and V (and the primitive direction count when D<=n).

An archive analogue is the [bounded-integer-lift atlas entry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md): a coarse residue can admit a long path, but the ordered integer lift restores constraints. Here the extra information is the width of a three-phase stencil, and the direction quotient keeps only what identifies a phase.
