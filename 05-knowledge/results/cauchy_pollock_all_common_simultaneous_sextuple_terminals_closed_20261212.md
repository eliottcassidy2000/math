# The full degree-ten Pollock sextuple has no common simultaneous terminal

In the mixed unramified (1:3),(1:6) sextuple profile, simultaneous integrality on a common rational disc is impossible **for every allowed pair of primitive orders**, through ten, including unequal raw depths. This rules out one terminal, not mixed integrality or a proper split above degree eight. Pollock remains open.

## Joining the outer read removes all the high-degree residue models

At simultaneous clearance the eighteen digits are distinct: each normalized outer level has six different chart pairs, and two levels with different chart-2 mark sets cannot exhaust the same six roots of the degree-six outer read. Hence they consist of three full Frobenius six-orbits. Replay the [degree-eight terminal enumeration](./cauchy_pollock_both_surplus_degree_eight_closed_20261212.md) through degree ten, then require the monic outer sextic U with constant zero (one can normalize both without changing its fibers). All three U-levels have six points, one rational and two conjugate. For each level there are exactly two chart-2 labels, with six distinct chart-pair tuples; the rational outer level carries the two quadratic chart-2 labels, while a conjugate outer level carries the rational label and a quadratic label.

The exact JavaScript finite-field replay over F3[u]/(u^6+u+2) produced 1,515 chart-2 and 3,456 chart-4 entries, indexed by triples of full orbits. Before imposing U there were 84 joined candidates (36 of degree pair (9,9), 30 of (10,10), and 6 each of (6,6), (7,9), (9,10)). The outer filter leaves **six triples (X,Y,U), all of degree (6,6,6)**. The top (6,5,4) coefficients of X,Y are (2,0,1) and (1,0,1); each pair has monic gcd of degree four.

To reproduce in Sage, in the cited enumeration replace the degree loop by `range(6,11)`, remove the earlier bank-size assertion, and replace its join block by the following:
```python
assert [sum(map(len,b.values())) for b in bank]==[1515,3456]
us=[Z^6+S([0]+list(c)) for c in product(range(3),repeat=5)]
count=Counter(); after=Counter()
for I, left in bank[0].items():
    if I not in bank[1]: continue
    xs=sum([orbits[i] for i in I],[])
    Utab=[]
    for U in us:
        z=list(map(U,xs)); lev=set(z)
        if len(lev)!=3 or sum(v^3==v for v in lev)!=1: continue
        parts=[[i for i in range(18) if z[i]==v] for v in lev]
        if any(len(J)!=6 for J in parts): continue
        Utab.append((U,z,parts))
    for X,a in left:
        for Y,b in bank[1][I]:
            x=[v^(3^i) for v in a for i in range(6)]
            y=[v^(3^i) for v in b for i in range(6)]
            C=Counter(zip(x,y))
            if len(C)!=9 or set(C.values())!={2}: continue
            pair=(X.degree(),Y.degree()); count[pair]+=1
            for U,z,parts in Utab:
                if any(len({x[i] for i in J})!=2 or
                       len({(x[i],y[i]) for i in J})!=6 or
                       ((z[J[0]]^3==z[J[0]]) != all(x[i]^3!=x[i] for i in J))
                       for J in parts): continue
                after[pair]+=1
                assert X.gcd(Y).degree()==4
                assert (X[6],X[5],X[4],Y[6],Y[5],Y[4])==tuple(map(K,[2,0,1,1,0,1]))
assert count=={(6,6):6,(7,9):6,(9,9):36,(9,10):6,(10,10):30}
assert after=={(6,6):6}
```

## A quotient modulo the common factor kills the last six

Let P_j be the exact monic mark cubic, obtained from −40s³+25s²+32259s+2j for j=2,4. The sum K=P₂(X)+P₄(Y) vanishes at all eighteen distinct digits lifted to the actual points. Modulo nine the chart polynomials have degree at most ten: clearance is at most 10k, and must be strictly below 10k when the primitive order is ten because the residue is sextic. Thus every term from degree eleven on vanishes modulo nine; degrees seven through ten have coefficients divisible by three. The cubic powers ignore these high coefficients modulo nine, and their degree-eighteen coefficients cancel because the two sextic leads are opposite modulo three. The square terms reach degree at most sixteen (two high terms multiply to zero). Consequently K has degree at most seventeen modulo nine and, by its eighteen unit-separated roots, is zero there.

Let G be any monic integral lift of the degree-four common residue factor. In the free ring (Z/9 Z)[Z]/(G), both chart reads are multiples of 3. Since both P_j have linear coefficient divisible by 3, their nonconstant terms vanish there. Their constant sum is 12/(−40)≡6 mod 9. The quotient is free with basis 1,Z,Z²,Z³, so this constant is nonzero, contradiction. Unlike the earlier top-coefficient argument, this quotient obstruction does not care that degree-ten corrections can reach degree sixteen.

Heraclitus's complete-splitting report, Ramanujan's common-cutoff decoder and Weil's exact subtraction point to keeping the full third read before comparing two projected traces. Here the actual third read is the outer sextic: it discards 78 pairs that would otherwise require high-degree lifting tests. Euler's separation between sparsity and registration is analogous to why the remaining common factor still registers in a quotient after high-degree terms disappear; no zeta assertion is used. Same [Paley](https://github.com/eliottcassidy2000/math/commit/05db30c87285319e98db09891af5aeedde713489), [tiling](https://github.com/eliottcassidy2000/math/commit/655e1169ff6d404b7bd459935447089d01a308db) and [class-group](https://github.com/eliottcassidy2000/math/commit/96f27780cab7b19d2f9e6094c073343b57c06b8d) archive draws.
