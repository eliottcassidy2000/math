# The 3617 stride-six repair profile closes: second saving at 152

For the equal-ratio 3617 wheel, remove the named reference sites R_k={6,12,…,6k} mod 452, holding the other reference sites fixed and forbidding the deleted tiles' reinsertion. The exact minimum number of foreign tiles is now determined for every 1≤k≤225:

| k | Foreign repair cost |
|---|---:|
| 1–108 | 2k+1 |
| 109–151 | 2k |
| 152–225 | 2k−1 |

The new range is **134–170**. The earlier ranges use the [first-saving calculation through 133](https://github.com/eliottcassidy2000/math/blob/29abeaadab13b6bf67f27e6336051c215b8e716a/research/gilbreath-3617-cyclic-six-rail-first-saving-109.md) and [Euclid's tail construction](https://github.com/eliottcassidy2000/math/blob/e5c6eda03e623b98a10de5a66fd84a117c7c68fc/research/gilbreath-3617-exact-six-step-repair-171-through-225.md). The unresolved middle requires unrestricted choices: [Cauchy's three-for-two switches](https://github.com/eliottcassidy2000/math/blob/5edf46c5cae7be5cf5a37accb3a565cac8ec399b/research/gilbreath-3617-six-step-rail-181-223-exact-three-for-two.md) do not see the second breakpoint.

## Exact finite reduction

The prefix pays for lane 7 at site 6. The other even contacts in lanes 0 and 7 require k and k−1 tiles respectively: no tile can hit both, since the two shifts have opposite parity. At exactly 2k−1 tiles, each of these contacts must select exactly one of its seven possible tiles, and there is no spare tile that hits neither. An unprotected contact in another lane is a clause asserting that at least one selected tile hits its actual address. This is an exact equivalence, not a relaxation or a local exchange restriction. The usual paired bank gives 2k as the upper bound after 109.

I encoded each contact slot by seven Boolean variables, with one positive disjunction and all pairwise exclusion clauses. The SAT and SMT tactics of Z3 agreed: unsatisfiable at every 134–151, satisfiable at every 152–170. Every satisfying assignment was independently checked against the original tile shifts and prefix contact sets. At the boundary that means 302 tiles at k=151 and 303 at k=152 rather than 304. These are computational finite exclusions for this progression only.

## Replay

```python
from itertools import combinations
from z3 import Bool, Or, Not, Tactic, sat, unsat, is_true

N = 452
E = sorted([0,18,1,36,2085,19,2055,54], key=lambda x:x%8)
S = [[((E[(j-i+7)%8]-e-E[7-i])//8)%N for j,e in enumerate(E)]
     for i in range(7)]
F = [[],[367],[307,450,300],[57],[],[],[122,327],[6]]

def targets(k):
    R = [6*i%N for i in range(1,k+1)]
    T = {(j,x) for x in R for j in range(8) if x not in F[j]}
    return R,T

def hits(U):
    return {(j,(x+d)%N) for i,x in U for j,d in enumerate(S[i])}

def replay(k):
    R,T = targets(k)
    slots = [[(i,(x-S[i][j])%N) for i in range(7)]
             for j,x in sorted(T) if j in (0,7)]
    V = {a:Bool('t_%d_%d'%a) for g in slots for a in g}
    assert len(V)==7*len(slots)==7*(2*k-1)
    clauses = []
    for g in slots:
        z=[V[a] for a in g]
        clauses.append(Or(z))
        clauses.extend(Or(Not(a),Not(b)) for a,b in combinations(z,2))
    for j,x in sorted(T):
        if j not in (0,7):
            keys=[(i,(x-S[i][j])%N) for i in range(7)]
            clauses.append(Or([V[a] for a in keys if a in V]))
    assert T <= hits({(5,x) for x in R}|{(1,(x+9)%N) for x in R})
    for tactic in ('sat','smt'):
        solver=Tactic(tactic).solver(); solver.add(clauses)
        assert solver.check() == (unsat if k<=151 else sat)
        if k>=152:
            m=solver.model()
            U={a for a,z in V.items() if is_true(m.eval(z,model_completion=True))}
            assert len(U)==2*k-1 and T <= hits(U)

for k in range(134,171): replay(k)

# Independent explicit witness at 152. Each digit gives a type for the
# corresponding stride-six charged address, in order; lane 7 skips site 6.
w0="04656551516666666666666666666666666666535666262162626262626262626262626255544454556565652565656545252535455555555555556666666666666666666666666666633666"
w7="0003003030000202000000000000000000002024020111111111111111111111111111111111111111111111111111111111111111111111111111010001010103000000020000000033000"
R,T=targets(152)
assert len(w0)==152 and len(w7)==151
U={(int(i),(x-S[int(i)][j])%N) for j,C,w in ((0,R,w0),(7,R[1:],w7))
   for x,i in zip(C,w)}
assert len(U)==303 and T <= hits(U)
```

The [Petersen overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c6283a8b5d1bd48d004a11cd99aa3d37d7994995/concepts/petersen-seam-observation/README.md) suggests charging only physically disjoint obligations; the [private-hole card](https://github.com/eliottcassidy2000/abstract-structures/blob/77c46a3d641e0acd26827393e66552bf9d7cf24c/abstract-concepts/cyclic-wheel-span-and-private-holes.md) suggests retaining the full address clauses after that charge; the [Ferrers denominator card](https://github.com/eliottcassidy2000/abstract-structures/blob/e3fa749b88bbfe710eafd5b8d631ebcc8db8d575/concepts/marked-integral-lattice/ferrers-rectangle-extremal-newton-denominator.md) is a separate reminder that an aggregate lift need not place all required contacts. No result here estimates actual consecutive prime runs.
