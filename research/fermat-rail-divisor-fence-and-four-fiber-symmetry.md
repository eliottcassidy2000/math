# The two-step Fermat divisor fence and the four-fiber orientation obstruction

Two exact extensions of the seminar's marked tests. The arithmetic theorem concerns two points on one rail at the same rung. The gluing theorem concerns the quadratic phase model on marked copies of the size-four metagraph. Neither asserts another Fermat orientation or a result about the eight-plane Hodge variety itself.

## 1. The 9/4 read has a divisor of a quartic, and a stronger height fence

Let M=S² be a power of two, S a positive integer. Write P_M(x)=2Mx−x²+1. If both h and (3/4)²h are positive integral square offsets, with 0<h≤M, put h=16u, B²=P_M(16u), C²=P_M(9u) and B,C>0. Use the common-squareclass comparison of the two rail positions:
  
    D=4C−3B, E=4C+3B;
    DE=16P_M(9u)−9P_M(16u)=7(144u²+1).

In particular D>0. This is the inverse 9/4 read on the squared heights, with its exact residual; treating the two square tests independently loses the integer D. Since B²≡1 mod u and 6DB=7(144u²+1)−D², squaring the latter modulo u gives the quartic constraint

    u | (7−D²)²−36D² = (D²−1)(D²−49).

The exceptional residuals can be eliminated exactly rather than thrown out as a sieve error. D=1 gives B=168u²+1 and M=u(1764u²+37)/2. D=7 gives B=24u²−1 and M=u(36u²+13)/2. In either case the bracket is odd and >1, impossible for a dyadic rung. D is odd because B is odd, and 3 does not divide DE. Hence D≥5 with D≠7. For these D the nonzero quartic has absolute value ≤D⁴, so D≥u^(1/4).

On the other hand, E≥6B≥6S√h since C>3B/4 and h≤M. From DE=7+(63/16)h²<4h² (h≥16) we obtain D<(2/3)h^(3/2)/S. Thus
     
    h > (3S/4)^(4/5).
     
This excludes even the two endpoints of a marked two-step rail below the fence. For M=2^(2^n) it grows as 2^((2/5)·2^n). It is not a lower bound for a single square offset with no rail. In a finite search, for any bounded D the candidate u's now come from divisors of a nonzero quartic independent of the rung, instead of being scanned in a fixed progression.

There is also a literal common-sign read. The factor 144u²+1 has only odd prime factors 1 mod 4 and is not divisible by 7, because −1 is a nonresidue at 7. Exactly one of D,E is divisible by 7, exactly once, and that factor is exactly the one 3 mod 4. Since D≡B mod 4, the mod-4 sign of the positive root B locates the entire 7-factor. At every odd p^a|u the two roots are individually ±1 modulo p^a, giving D≡±1 or ±7 modulo p^a. No assumption that the signs agree at different primes is needed. If d=v₂(u)≥1 and e=v₃(u), the corresponding stronger congruences are D≡±1 or ±7 modulo 2^(2d+1) and 3^(e+1). Indeed v₂((P_M(9u)−1))=2d and v₂((P_M(16u)−1))=2d+8, using 16u≤M; at 3 the 3B term gains one power and P_M(9u)−1 is divisible by 3^(e+2). For any of these moduli m, a positive D different from 1,7 has D≥m−7. Thus the original marked depth requirement improves the height fence via D, not just by making the progression sparser.

For a three-point rail (16u,12u,9u) on a Fermat rung n≥3, necessarily 85|u. Here M≡1 mod 5 and 17; for p=5 or17 the only residue u for which 1+2au−(au)² is a square or zero for all a∈{16,12,9} is 0. A complete 5+17 residue replay: form R={x*x % p : 0≤x<p}; keep precisely those 0≤u<p for which all three evaluations lie in R. At 257 the same replay retains 31, so the all-three test is not asserted to force every earlier Fermat prime.

## 2. Doubling the quartet: rotation admits a free gluing, reflection forbids it

Let R=Z/4 and let a packet be R⁴ with q(x)=(x₁²+x₂²+x₃²+5x₄²)/8 mod Z. The three 1-label places are the three singleton fibers and the 5-label place is fixed. For two identical packets use q⊕q. Permuting the first three places simultaneously in both packets is a model symmetry on those equal labels; this does not assert an automorphism of the underlying unmarked tournament metagraph.

Write P=(123). The average (1+P+P²)/3 over R splits a packet orthogonally into V={x₄=0, x₁+x₂+x₃=0} and F={(a,a,a,b)}, each free of rank two. The form on F is (3a²+5b²)/8. Both summands are nonsingular. On V, P²+P+1=0 and P−P⁻¹ is invertible. The rotation-equivariant anti-isometry T_V=1+2P satisfies q(T_Vv)=3q(v)=−q(v): take a sum-zero integral lift and use v·Pv=−(v·v)/2, and q(v)∈(1/4)Z/Z. On F exchange coordinates (a,b)↦(b,a), an anti-isometry since 3=−5 mod 8. The graph of their direct sum in the two packets is a diagonal-C₃-invariant free metabolizer.

By contrast, any diagonal-S₃-invariant metabolizer first splits into the V- and F-parts by the same average. Each part is isotropic of order 16, by nonsingularity and maximality of the total order. All three nonzero residues of V have q₄=2, so any nonzero isotropic residue space in V⊕V projects injectively to either copy. It is C₃-invariant, hence has dimension two and is a graph. Its lift is then a free graph of an anti-isometry V→V: either projection is already surjective modulo 2, hence surjective over R, and both have order 16. An operator commuting with P has form a+bP (a cyclic vector and its P-image form a basis); commuting also with a transposition requires b(P−P⁻¹)=0, so it is a scalar. An invertible scalar is odd and preserves q, not −q, on a vector with q=1/4. Therefore the V-residue must be zero. The maximum S₃-invariant free rank is two, attained, and the best type is (Z/4)²×(Z/2)⁴. In particular permutation symmetry of the equal labels cannot be imposed for free.

Exact counts: the six rotating anti-isometries on V are all a+bP with a²−ab+b²=3 mod 4. They are exactly the ordered distinct nonzero pairs (a,b) in {1,2,3}², paired by reflection without fixed points. The fixed sector F⊕F with labels (3,5,3,5) has two maximal binary shadows, the two matchings of its 3-labels to its 5-labels (each shadow contains the all-ones vector). The existing [rank-two lift count](https://github.com/eliottcassidy2000/math/commit/3d4b00da4e350f9bf495d792ea3fa64be08eba39) gives four lifts of each shadow. The cross-packet matching gives the four graphs of signed coordinate swaps; the within-packet matching gives four non-graphs. Thus there are 48 diagonal-C₃-invariant free gluings, 24 graphs, and zero diagonal-S₃-invariant free gluings. There are eight diagonal-S₃-invariant gluings of the maximal torsion type above (unique 2(V⊕V) combined with the eight F-lifts).

## Connections from the archives

- [Twin-sandwich integral Smith shift](https://github.com/eliottcassidy2000/math/commit/cf1192efc9a4eb245af1cd11d4e676eea7797bde) and [paired metagraph exchange](https://github.com/eliottcassidy2000/abstract-structures/commit/37e8ac881a6c96e96cc2484b77a7872d4ced9a9e): keep the integral defect after the rational two-step comparison, and keep the ordered action after forgetting labels.
- [Marked binomial Smith staircase](https://github.com/eliottcassidy2000/math/commit/9577bfe7a6499561083e4f5e001eb5993ed6f279): remove the universal denominator before charging the unavoidable residual.
- [Noisy reflection-bit masks](https://github.com/eliottcassidy2000/math/commit/f202234ede4e80041157e934646f19dfbe0b1d58): the reflection here has no invariant repair at full rank, even though a marked rotation does.
- [Pisano individual-digit clocks](https://github.com/eliottcassidy2000/math/commit/56ac86f48e983c77daf025f936631421d1f22a73): preserve actual local depth, not merely the phase on reduction. These are transfers of methods, not identifications of the underlying objects.
