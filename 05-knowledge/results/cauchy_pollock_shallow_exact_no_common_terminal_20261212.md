# No unsplit common-disc terminal in the shallow-exact Pollock sextuple

In the mixed unramified (1:3),(1:6) profile, let the shallower read have exact primitive order six, with deeper order seven or eight. No terminal clearance survives on a common rational disc: simultaneous clearance is impossible, and the last shallow-only exception is impossible. Together with the [deeper-first exclusion](./cauchy_pollock_unequal_shallow_exact_sextuple_common_terminal_20261212.md), this means **an actual surviving chart must split the rational sextuple packet before either read clears**. It does not say such an earlier split exists or settles Pollock.

## The last shallow-only case

The previous proof leaves physical scale k=1 and six occupied digits if only the exact shallow read P becomes integral. Its residue polynomial is L³ with L quadratic. Each of the three shallow labels has exactly six parameters, already saturating the degree-six reduction of P minus that label. The six occupied digits are the six distinct roots of H_e(L), with both inverse digits of each target value present. Each digit has multiplicity exactly three for P minus its own mark, so it contains exactly three parameters (at most three by saturation, and eighteen total).

The divided derivative R=P'/3 mod 3 has degree at most six, degree-five coefficient twice the unit sextic lead, and vanishes at each of those six digits by the triple factorization in each residue disc. Thus it is proportional to H_e(L). But the latter polynomial has zero degree-five coefficient: its cubic term is the cube of a quadratic in characteristic three, and its remaining terms have degree at most four. This eliminates the last shallow-only exception without making any assumption about the deeper reader's next relative digit.

## Simultaneous clearance: all residue pairs still reduce to sextics

Write X,Y for the normalized chart-2 and chart-4 polynomials on the disc and U for the normalized outer read of degree six. The degree-six normalization of U and the eighteen-distinct-digit argument are identical to the [marked companion gate](./cauchy_pollock_sextuple_packet_low_depth_companion_gate_20261212.md): for each of the three exact outer levels the six chart pairs are distinct, so all six first digits in that fiber are distinct. Two outer levels cannot coalesce in U reduction, because each would exhaust all six roots of its reduced polynomial yet their chart-2 mark sets differ. Thus the three source cycles keep their full length six in the residue and we must see three degree-six Frobenius orbits over F_3. Each chart label occurs six times and each ordered pair occurs twice. The labels are the roots of H_2(Y)=Y³-Y²+2 and H_4(Y)=Y³-Y²+1.

The exact shallow reader has residue degree six; the deeper read has residue degree at most eight. Here is a finite exhaustive residue test on those **unequal-depth** degree caps. Enumerate the 2*3^6 sextics over F_3 for the shallow reader. Select precisely those for which its marks arise on three full Frobenius orbits with six per label. For any such sextic, assigning one of three deeper marks to each orbit representative gives 27 possible full covariant lists. A polynomial of degree at most eight is uniquely determined by the first nine distinct evaluations, so interpolate there and test all eighteen positions and rational coefficients. The final filter requires two occurrences of every ordered mark pair. An exact JavaScript field replay gave:
```
shallow reader    sextics after orbit counts   F3 companions before pair test   after pair test
chart 2                         18                         6                          6
chart 4                         39                        45                          6
```
The 39 extra companions before the last filter for chart 4 are constant chart-2 reads, hence irrelevant. Every surviving pair has degree six for both reads. In unshifted coordinates their respective coefficients at degrees (6,5,4) are already (2,0,1) and (1,0,1).

A portable Sage replay of the same exact enumeration (the executed replay used the same irreducible polynomial, interpolation, and filters over integer-coded field elements):
```python
from itertools import product
F = GF(3)
P0.<z> = PolynomialRing(F)
K.<u> = GF(3^6, modulus=z^6+z+2)
A.<T> = PolynomialRing(K)
H = [T^3-T^2+2, T^3-T^2+1]
marks = [tuple(h.roots(multiplicities=False)) for h in H]
orbits = []
seen = set()
for a in K:
    if a in seen: continue
    o = [a]; b = a^3
    while b != a:
        o.append(b); b = b^3
    seen.update(o)
    if len(o)==6: orbits.append(o)
for e in range(2):
    counts = [0,0,0]
    for lead in (1,2):
        for lo in product(range(3), repeat=6):
            p=A(list(lo)+[lead])
            ls=[o for o in orbits if p(o[0]) in marks[e]]
            if len(ls)!=3: continue
            xs=sum(ls,[]); es=list(map(p,xs))
            if any(es.count(r)!=6 for r in marks[e]): continue
            counts[0]+=1
            for seed in product(marks[1-e], repeat=3):
                ys=[r^(3^i) for r in seed for i in range(6)]
                q=A.lagrange_polynomial(list(zip(xs[:9],ys[:9])))
                if any(c^3!=c for c in q) or list(map(q,xs))!=ys: continue
                counts[1]+=1
                if any(list(zip(es,ys)).count((a,b))!=2
                       for a in marks[e] for b in marks[1-e]): continue
                counts[2]+=1
                X,Y=(p,q) if e==0 else (q,p)
                assert X.degree()==Y.degree()==6
                assert (X[6],X[5],X[4],Y[6],Y[5],Y[4])==(2,0,1,1,0,1)
    assert counts==([18,6,6] if e==0 else [39,45,6])
```
Interpret the final tuple as elements of K (in Sage integer comparisons coerce into the field).

## The higher coefficients do not save the mod-nine lift

At a physical scale k>=1, each read has raw clearance <=8k. Terms of degree >=10 therefore vanish modulo 9; terms of degrees 7,8,9 are divisible by 3 by the residue test, even if some survive modulo 9. Let P_2,P_4 be the monic exact marked cubics from the [mod-nine coefficient calculation](./cauchy_pollock_sextuple_depth_thirteen_mod_nine_obstruction_20261212.md). The polynomial K=P_2(X)+P_4(Y) vanishes at all eighteen actual points. Modulo nine the cubic powers ignore all degree corrections divisible by three. Their degree-eighteen coefficient vanishes because the sextic leads are opposite, so the cubic contribution has degree <=17. Quadratic terms have degree <=15: the low parts have degree at most six, multiplication of two high parts gives a factor nine, and a mixed low-high part has degree at most 6+9. This is the reason we do *not* need the older assumption that degree eight already vanishes mod nine.

The Z^16 coefficient in the cubic part is 3(2²*1+1²*1)=6 mod 9, as only index triples (6,6,4) and (6,5,5) may contribute and both fifth coefficients vanish mod 3. Hence K is nonzero modulo nine with degree <=17. Eighteen distinct residues imply unit argument differences among the actual points, forcing divisibility by their monic product even over the mod-nine ring. This is impossible.

Thus the common-chain terminal alternatives are exhausted. Next focus on the first proper partition of the source cycles, where the smaller raw depth and smaller clearance need not give dominance of the same relative depth. This carries the same Pollock archive draws [marked Paley packing](https://github.com/eliottcassidy2000/math/commit/05db30c87285319e98db09891af5aeedde713489), [tiling-leg pairing](https://github.com/eliottcassidy2000/math/commit/655e1169ff6d404b7bd459935447089d01a308db), and [exponent thresholds](https://github.com/eliottcassidy2000/math/commit/96f27780cab7b19d2f9e6094c073343b57c06b8d). The arriving fixed-radius coupon argument motivates tracking full-period source cycles rather than losing them in the projected digit census, but is not used as an arithmetic premise.
