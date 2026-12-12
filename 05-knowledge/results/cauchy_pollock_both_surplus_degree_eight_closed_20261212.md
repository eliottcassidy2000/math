# The mixed Pollock sextuple cannot have both primitive orders at most eight

In the mixed unramified (1:3),(1:6) profile, at least one reader must now have primitive order nine or ten at the sextuple residue. The [degree-eight split gate](./cauchy_pollock_two_surplus_no_first_split_degree_eight_20261212.md) showed that two readers of primitive order at most eight must remain on a common rational disc until one clears. This note closes both kinds of such terminal. Pollock's conjecture remains open.

Normalize on the common disc at physical scale k≥1. The outer read U has exact clearance 6k and residue degree six, by its six points per outer level. Both chart orders are at most eight, so their nonconstant clearances are ≤8k and their cleared residue degrees ≤8. At this scale we keep the [same three source six-cycles and marked pairs](./cauchy_pollock_rational_triple_sextuple_exact_primitive_all_depth_20261212.md).

## Mixed integrality: six triple digits exactly

Let J be the integral reader. The other reader is nonintegral and bounds the number of occupied digits by eight. Every digit is monochrome in J. The derivative of J's reduction has ≥18−8 roots counted with multiplicity, hence vanishes identically. Therefore the reduction of J is L³ with quadratic L: degree must be at least six by the six points per label, and is at most eight. Each exact label saturates the sextic reduction after subtracting its mark, so occupied sizes are three or six.

The additional scaling bound improves to w_J<8k: otherwise the unit eighth Hasse term would survive (and if the primitive order is below eight, the inequality is automatic). Therefore all terms of degree ≥9 vanish modulo nine, and R=J'/3 modulo three has degree ≤7. Its coefficient of degree five is twice the unit sextic lead. A size-three digit contributes at least one root of R and a size-six digit at least four, by exact local factorization before differentiation and division. If the numbers of these digits are q3 and q6, then q3+2q6=6, implying 6+2q6≤7 and q6=0. There are six triple digits.

**If J is chart 2**, every occupied digit is in F9. Its mark is in F9, so the equation L(z)³=mark is a quadratic over F9 after inverse Frobenius; any root in the unramified sextic residue field lies in F9, since a quadratic extension of F9 has degree four over F3. Frobenius squared fixes each digit and cycles chart 4. Each triple digit therefore consists of one full chart-4 orbit at a single outer level (outer is fixed by Frobenius squared and all chart-4 marks are distinct in the orbit). Every outer level occupies two triple digits. Distinct outer levels are distinct after normalization in residue, since otherwise their disjoint triple pairs overfill degree six. Thus U is pure cube in residue, and U'/3 modulo three vanishes on all six digits by the same exact factorization. It has degree at most six, by exact clearance 6k, and unit degree-five coefficient. But the six digits are the roots of H₂(L), whose degree-five coefficient is zero. Proportionality contradicts that unit coefficient.

**If J is chart 4**, its six digits are in orbits of length divisible by three. Two orbits of length three would each contain nine points, impossible because each source six-cycle maps into just one digit orbit. Thus all six digits form one orbit of length six. The other read has degree ≤8, so it is simple at every occupied digit. Its three chart-2 labels are all distinct at each digit by injectivity. Also every digit contains exactly one point of the rational outer level, since this level is Frobenius-fixed and contributes six points in total. Every digit contains a swapped outer level as well. Since all share a digit with the rational level, the normalized U-levels coincide in residue. Each of the six digits is a simple root of the common outer reduction after the level subtraction. Hence neither swapped level can put two points on one digit; all three outer levels occur once there. Unit divided differences for both U and the nonintegral chart-2 reader now give an affine identification of the same three rescaled outer residues with the chart-2 triple at **every** digit. Explicitly all pairwise outer separations have valuation 6k+b₂−w₂, using w₂ for chart-2 clearance. Differences divided by that common power and by the corresponding argument difference give unit slopes; the target chart-2 label set has trivial affine stabilizer, so the identification is unique. But each outer level actually carries two different chart-2 labels across these six digits. This contradicts uniqueness. Neither mixed terminal survives.

## Simultaneous integrality: exact finite residue replay

If both integral, all eighteen points have distinct first digits. Each outer fiber has six different chart pairs, and if two different outer fibers shared a reduced level of U, they would use the same six distinct digits. Their chart-2 label sets differ, so that is impossible. Therefore the digits form three full orbits of length six. The marked rational chart-2 label occurs on exactly one of those orbits, and every ordered chart pair occurs exactly twice overall.

Enumerate the residue polynomials of degrees 6–8 over F3, and index each by a three-element set of full orbits on which its labels appear. Use all three-orbit subsets, not just those for which the candidate has no extra orbits. Taking the orbits in two banks separately gives 177 chart-2 entries after the single rational-orbit filter and 456 chart-4 entries. Join on the same three orbits and retain 2 occurrences of each pair. Exact replay gives **six** pairs; all have degrees (6,6) and the coefficients at degrees (6,5,4) are respectively (2,0,1) and (1,0,1). No pair of degree seven or eight survives. The calculation used integer-coded F729; this Sage version enumerates the same objects.
```python
from itertools import product, combinations
from collections import defaultdict, Counter
F=GF(3)
R.<t>=PolynomialRing(F)
K.<u>=GF(3^6,modulus=t^6+t+2)
S.<Z>=PolynomialRing(K)
H=[Z^3-Z^2+2,Z^3-Z^2+1]
marks=[set(h.roots(multiplicities=False)) for h in H]
orbits=[]; seen=set()
for a in K:
    if a in seen: continue
    orbit=[a]; b=a^3
    while b!=a:
        orbit.append(b); b=b^3
    seen.update(orbit)
    if len(orbit)==6: orbits.append(orbit)
assert len(orbits)==116
bank=[defaultdict(list),defaultdict(list)]
for d in (6,7,8):
    for lead in (1,2):
        for c in product(range(3),repeat=d):
            f=S(list(c)+[lead])
            v=[f(o[0]) for o in orbits]
            for j in (0,1):
                for I in combinations([i for i,z in enumerate(v) if z in marks[j]],3):
                    w=[v[i] for i in I]
                    if j==0 and sum(z^3==z for z in w)!=1: continue
                    bank[j][I].append((f,w))
assert [sum(map(len,b.values())) for b in bank]==[177,456]
count=0
for I, left in bank[0].items():
    for X,a in left:
        for Y,b in bank[1].get(I,[]):
            C=Counter((x^(3^i),y^(3^i)) for x,y in zip(a,b) for i in range(6))
            if len(C)!=9 or set(C.values())!={2}: continue
            count+=1
            assert (X.degree(),Y.degree())==(6,6)
            assert (X[6],X[5],X[4],Y[6],Y[5],Y[4])==(K(2),K(0),K(1),K(1),K(0),K(1))
assert count==6
```

Both clears are ≤8k, so coefficients of degree ≥10 vanish modulo nine, and degrees 7–9 are divisible by three from the residue test. The [same mod-nine coefficient obstruction](./cauchy_pollock_shallow_exact_no_common_terminal_20261212.md) now applies without a primitive exact-six hypothesis. The sum of exact monic cubic compositions has degree ≤17 modulo nine (opposite sextic leads cancel in degree 18, high coefficients divisible by three do not affect cubes, and quadratic terms reach at most degree 15). Its degree-sixteen coefficient is 6 modulo nine. Eighteen unit-separated exact roots are impossible. This closes simultaneous integrality.

The remaining mixed sextuple now has a degree-nine or degree-ten shallower reader if depths are unequal (the deeper reader remains capped at eight); at equal depths at least one primitive order is nine or ten. The proofs retain actual orbit incidence rather than merely collecting label counts. The [exact coefficient read through coincident ordinates](https://app.slack.com/archives/C0CR5PHT4LR/p1797060738966529?thread_ts=1797042152.319319) from Ramanujan informed the distinction between overlapping projections and a joined marked table; Hadamard's fixed bank suggested preserving the full eligible support rather than selecting a convenient subset in advance. Same [Paley](https://github.com/eliottcassidy2000/math/commit/05db30c87285319e98db09891af5aeedde713489), [tiling](https://github.com/eliottcassidy2000/math/commit/655e1169ff6d404b7bd459935447089d01a308db), and [class-group](https://github.com/eliottcassidy2000/math/commit/96f27780cab7b19d2f9e6094c073343b57c06b8d) archives.
