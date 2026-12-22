# Four signed triple phases force an Eisenstein equianharmonic chart

An exact obstruction to adding a fourth distinct triple event to the [primitive five-site Pythagorean reciprocal construction](https://github.com/eliottcassidy2000/math/blob/96c756337ebea35e36d3a037fb70634df4021dc2/research/riemann-erdos-five-site-pythagorean-triple-face-nineteen-twelfths.md). It applies to four pairwise nonproportional linear forms squared and then used as reciprocal face factors. It does not exclude higher-degree carriers, direct quartet phases or arbitrary integer offsets.

A triple phase of linear forms L_i is a projective argument (x:y) at which the three corresponding L_i² agree. Work over a field of characteristic other than 2,3. Pairwise nonproportional means no pair vanishes simultaneously; therefore at triple phases values are nonzero. Each pair has exactly two equality phases (the two signs).

**Theorem.** Four distinct triple phases, one for each of the four triples of four forms, exist iff the field contains a primitive sixth root a satisfying a²-a+1=0. After a common invertible change of the two variables and sign changes of individual forms, their unique normalized form is

    L1=x, L2=y, L3=a x+(1-a)y, L4=(1-a)x-a y.

In particular no real (hence no rational) linear-form square carrier has four distinct triple phases. If a fourfold phase already exists, no distinct triple phase exists: at any second triple phase the equality sign of each of its three pairs would have to reverse, giving a contradictory product of signs around the triangle. The same argument proves a triple cannot have two distinct phases.

## Proof

Use L1,L2 as coordinates. The 123 and 124 phases must be the two distinct pair phases y/x=1,-1. Sign changes of L2,L3,L4 give L3=a x+(1-a)y and L4=c x+(c-1)y, since at (1,1) and (1,-1) we may require their values to be 1. Nonproportionality gives a,c not 0 or 1.

At the distinct 134 phase, both L3 and L4 must take value -1 when x=1: the positive branches are already used at respective phases 1 and -1. Equating the other two ratios y/x gives

    (-1-a)/(1-a) = (-1-c)/(c-1), hence ac=1.

For the 234 phase write the equality with L2. The already used 123 branch is L3=+y and 124 branch is L4=-y. The new phase must satisfy L3=-y and L4=+y, giving

    a x+(2-a)y=0, c x+(c-2)y=0,
    hence ac=a+c.

The determinant calculation also covers phase infinity. Combining gives a+c=ac=1, so a²-a+1=0 and c=1-a. Conversely for such a the pair determinants are nonzero (including det(L3,L4)=1), all four named phases exist and are distinct. Writing r=1-2a, the four ratios y/x are 1,-1,r,r/3, and r²=-3. They cannot coincide when characteristic is not 2 or 3.

Their cross-ratio (1-r)(-1-r/3)/((1-r/3)(-1-r)) is (1-r)/2=a. This is the equianharmonic four-point chart (the elliptic double cover of the four branch points has j=0). The obstruction is not merely that a fourth phase was missed in the search: it forces the specific Eisenstein field.

## Finite primes and lifts

For p>=5, four distinct normalized triple phases exist over F_p exactly at p=1 mod 3. Indeed a has order six and F_p^* is cyclic. At every such prime there are exactly two normalized solutions, each lifting uniquely modulo every p^k because 2a-1 is a unit. The same determinant identities give necessity and sufficiency over Z/p^k when all pair determinants are units and the phases are distinct mod p. Thus the omitted fourth phase has an exact split-prime architecture, not an unrestricted CRT slot. It is still only a local phase chart; choosing these roots independently at many primes does not construct a small global real coefficient matrix.

Exhaustive direct phase scans of all 60,669 normalized pairwise-nonproportional (a,c) charts over primes 5<=p<100 found 22 successful charts: exactly two at each of 7,13,19,31,37,43,61,67,73,79,97 and none otherwise. This checks the signed equality definition independently of the polynomial elimination.

## Connections

- [Projective Frobenius defect in tournament edit cubes](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/cauchy_tournament_dictionary_projective_frobenius_defect_20261211.md): the parity of a named orbit is an invariant of its sign lift, not merely its projected permutation. Here a second equality phase reverses every shared sign and the three-edge cycle detects the impossibility.
- [Golay 89-state pair-of-pants torsion gluing](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/golay23_89_torsion_pants_minimal_gluing_erdos_20261212.md): replacing named signs by their marginal equality counts loses the needed composability. Here all six shared pair-phase relations impose ac=a+c=1 globally.
- [Modular two-three order-six fork](https://github.com/eliottcassidy2000/math/blob/51745718b768251ba66e469ce18752c4057da789/07-reflections/modular-two-three-v4-order-six-fork-codex-20260727.md): the surviving fourth phase is literally controlled by a primitive order-six root, not simply the cardinality six of the K4 pair set. The Eisenstein split-prime condition and equianharmonic cross-ratio give an exact arithmetic version; they are not identifications of the modular and tournament groups.

Next: use multiple polynomial parameter functions or a genuinely nonreal coefficient chart followed by field norm, tracking the degree and the valuation of each conjugate. The real obstruction proved here does not pass unchanged to norm-polynomial carriers. No improvement of the five-site moment exponent is claimed by this exclusion.
