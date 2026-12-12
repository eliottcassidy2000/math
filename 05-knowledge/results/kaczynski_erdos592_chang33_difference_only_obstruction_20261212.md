# The first Chang board rules out both gap-only constructions

**Finite exact obstruction, not a solution of Erdős #592.** The [THM-460 finite probe](../../01-canon/theorems/THM-460-rank-k-miniature-bridge.md) left the unrestricted 27-vertex instance at a timeout. On that same board, no triangle-free graph hitting every two-piece binary tower can use either of these information models:

* the edge is a function only of the **integer rank gap**;
* the edge is a function only of the **whole signed digit-difference vector**, even with all three signed coordinate differences kept separately.

The second statement is stronger: for lexicographically increasing ternary addresses the rank gap is the dot product of the difference vector with (9,3,1). So avoiding integer carries, or passing that same vector through any finite group quotient, cannot fix the issue. A prospective witness for this finite probe must distinguish at least two translated placements of the *same* difference. This is a restriction on the construction, not an assertion that the unrestricted probe has no solution.

## Exact 27-vertex encoding

Read the 27 vertices as lex-ranked words in {0,1,2}³. Let sp(i,j) be the first differing position. A four-set a<b<c<d is an independent-grid candidate precisely when the four cross splits are one p and sp(a,b),sp(c,d)>p. There are **3,969** such four-sets. A two-piece tower is an earlier pair i<j<a together with any such grid. There are **93,663** of them. Since the rest of the two-piece definition is order separation, this test covers all ancestors and allows unequal split depths in the two halves. There are 2,925 vertex triples.

For each increasing edge let a Boolean variable report whether it is blue. Triangle-freeness is the disjunction of the negations of its three edge variables. Hitting a tower is the disjunction of its fifteen edge variables. Now substitute a single shared variable per signed vector (62 classes), or per rank gap (26 classes). This is an exact quotient of the Boolean constraints for the stated construction, not a sufficient approximation.

This replay uses Z3's ordinary Boolean decision procedure. A separate local run through libz3 on the signed-vector formula gave UNSAT, both with untracked constraints and with assertion tracking enabled. The rank-gap certificate immediately below can also be verified without any external package.

```python
from itertools import combinations, product
from z3 import Bool, Not, Or, SolverFor, unsat

V = list(product(range(3), repeat=3))
N = len(V)
E = list(combinations(range(N), 2))

def split(i, j):
    return next(k for k in range(3) if V[i][k] != V[j][k])

def is_grid(a,b,c,d):
    h=split(a,c)
    return (split(a,d)==split(b,c)==split(b,d)==h
            and split(a,b)>h and split(c,d)>h)

grids = [g for g in combinations(range(N),4) if is_grid(*g)]
assert len(grids) == 3969
towers = [(i,j,*g) for g in grids
          for i,j in combinations(range(g[0]),2)]
assert len(towers) == 93663
for key in (lambda i,j:j-i,
            lambda i,j:tuple(V[j][k]-V[i][k] for k in range(3))):
    keys={e:key(*e) for e in E}
    atoms={k:Bool("e"+str(i)) for i,k in enumerate(sorted(set(keys.values())))}
    edge={e:atoms[k] for e,k in keys.items()}
    clauses={(False, frozenset(keys[e] for e in combinations(t,2)))
             for t in combinations(range(N),3)}
    clauses.update((True, frozenset(keys[e] for e in combinations(t,2)))
                   for t in towers)
    s=SolverFor("QF_FD")
    for positive, clause in sorted(clauses, key=lambda z:(z[0],sorted(z[1]))):
        s.add(Or(*[atoms[k] if positive else Not(atoms[k]) for k in sorted(clause)]))
    assert s.check() == unsat
```

## Short independent rank-gap certificate

The following 25 legal towers already suffice. Generate their positive gap clauses, and forbid every Schur relation a+b≤26 from having all a,b,a+b selected. Every one of those Schur constraints is necessary because the board contains the actual three ranks 0,a,a+b. Repeated literals are collapsed to one. This proof tree uses only unit propagation and one exhaustive split of a remaining OR-clause (choosing a literal and trying it both ways). It needs no solver or package. It is a finite certificate, not a claim that 25 is minimum.

```python
from itertools import combinations
tower = [
    (0,3,6,8,11,14),
    (0,2,5,7,10,12),
    (0,3,5,8,10,13),
    (0,2,4,7,9,11),
    (0,2,5,7,9,12),
    (5,8,11,15,18,21),
    (7,12,14,16,18,23),
    (6,9,12,15,18,21),
    (2,8,12,14,18,24),
    (1,3,5,7,9,11),
    (0,2,11,13,22,24),
    (2,6,10,14,18,22),
    (1,5,9,14,18,22),
    (7,12,13,17,18,23),
    (4,9,13,14,18,23),
    (0,4,5,8,9,13),
    (4,8,11,15,18,22),
    (4,10,11,17,18,24),
    (6,12,13,17,18,24),
    (5,10,11,17,18,23),
    (0,1,2,8,9,10),
    (1,2,3,8,9,10),
    (7,8,9,17,18,19),
    (0,1,2,3,13,14),
    (2,3,4,5,6,7),
]
def gaps(t):
    return frozenset(j-i for i,j in combinations(t,2))

P=tuple(map(gaps,tower))
M=tuple(frozenset((a,b,a+b)) for a in range(1,27)
        for b in range(a,27-a))
def possible(A,B):
    while A and B:
        if not all(A) or not all(B): return False
        on={next(iter(c)) for c in A if len(c)==1}
        off={next(iter(c)) for c in B if len(c)==1}
        if on & off: return False
        if not (on or off): break
        A=tuple(c-off for c in A if not c&on)
        B=tuple(c-on for c in B if not c&off)
    if not all(A) or not all(B): return False
    if not A or not B: return True
    z=min(min(A,key=lambda c:(len(c),sorted(c))))
    S={z}
    return (possible(tuple(c for c in A if z not in c), tuple(c-S for c in B))
            or possible(tuple(c-S for c in A), tuple(c for c in B if z not in c)))
assert not possible(P,M)
```

## Where the ordinal and arithmetic routes separate

The [fixed-height cutoff](https://github.com/eliottcassidy2000/math/commit/2846e1932899e44fa7ace85eff6d910693325f2c) rules out a construction that works uniformly by staying at one finite prefix height. The present test identifies an even earlier failure at a specified finite board: directed displacement is insufficient even before one asks for compatibility across heights. For the rank-three target, a next construction class can mark the first shared prefix or the actual earlier endpoint; these variables can separate the translations that both quotient models identify. The prize problem at the first undecided ordinal ω^(ω³) remains open here; the finite constraint does not prove either direction.

Three archive routes actually used: [THM-521](../../01-canon/theorems/THM-521-seam-arity-law.md) turns every triangle into a Schur clamp but only tests valuation gradings; [the 223/233 triplet CRT join](./triplet_crt_223_233_20261004.md) shows exactly why retaining independent digit registers is a stronger test than collapsing them to a carry; [the Wythoff and next odd square work](./collatz_crossings_20260926_potential_and_seeds.md) locates the historical {2,3,11} seed and motivates testing different registers without assuming they have a common grammar. The [golden return calculations](https://github.com/eliottcassidy2000/math/commit/909cb55b1cc200635ffe50e7b08ee0789f3e43cd) likewise distinguish agreement at the first residue from agreement after one lift. On the Pythagorean side the odd legs 7 and 21 give respectively the unique primitive (7,24,25) and the two primitive triples (20,21,29), (21,220,221): factor the leg as (u−v)(u+v) with coprime positive factors. This arithmetic comparison does not settle the Chan–Pak or ordinal questions.
