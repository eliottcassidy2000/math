# Exact inverse-minimum densities sharpen the Collatz repetition margin at any fixed depth

**Proved for every fixed depth, with exact values through six.** Refines the [one-inverse-fiber coefficient 3/32](https://github.com/eliottcassidy2000/math/blob/921070423677c9778279745e799caab855c7b8e1/research/shannon-collatz-critical-prefix-one-inverse-fiber.md). At depth six the coefficient of log T in the near-critical growth bound is at most **12355/262144** (about .04713), about half the one-fiber coefficient. This is a repetition criterion, not a proof of Collatz.

Write F for the odd-to-odd map on positive odd integers. Use only starts and endpoints coprime to three, as allowed after the first odd step. For each odd y coprime to three let u_d(y) be the smallest positive such start whose d-th odd iterate is y. Let D_d be the natural density among positive integers of these representatives. The sets of representatives are nested: a smaller d-step competitor for the representative at depth d+1 would also be a smaller (d+1)-step competitor. One never counts multiple starts for the same endpoint.

| Depth | Representative density | Log correction coefficient |
|---:|---:|---:|
| 1 | 9/32 | 9/32/3 |
| 2 | 61/256 | 61/256/3 |
| 3 | 419/2048 | 419/2048/3 |
| 4 | 1463/8192 | 1463/8192/3 |
| 5 | 5181/32768 | 5181/32768/3 |
| 6 | 37065/262144 | 12355/262144 |

## Exact recursion with no valuation cutoff assumption

An inverse step of valuation a≥1 maps y to z=(2^a y−1)/3 if the result is integral. At a node with l inverse steps remaining, keep y modulo 3^(l+1), and compare first-step exponents a from 1 through 2·3^l. This suffices: the order of 2 modulo 3^(l+1) is 2·3^l. If a is larger, subtract the period. This preserves z modulo 3^l, keeps z a positive odd integer coprime to three whenever it was one before (an integral inverse of positive odd y with a≥1 is positive odd), and strictly decreases z. Every subsequent admissible inverse step remains admissible on the reduced z: congruence propagates by losing one ternary digit per step, and positivity is automatic. The subsequent affine maps are increasing. Therefore an omitted exponent cannot yield a minimum. The same argument recurses down the entire valuation word.

For each residue class there are consequently finitely many charts x=(2^A y−E)/3^d. At large y, least x is exactly smallest A, then largest E. If the chosen remaining chart at z has parameters A',E', composing with the first reverse step gives A=a+A' and E=2^A'+3E'. This comparison is valid within each residue class eventually; finitely many exceptions do not affect density or the logarithmic coefficient.

Fix a nonzero mod-three class modulo 3^(d+1), and take its odd lift modulo 2·3^(d+1). Its eventual minimal representatives form one progression of spacing 6·2^A. The progressions for different endpoints are disjoint since F^d is a function. Sum their reciprocal spacings to obtain D_d. As a finite union of progressions up to finitely many exceptions, these representatives have counting function D_d X+O_d(1) and reciprocal sum D_d log X+O_d(1).

## Repetition criterion

On an infinite nonrepeating positive orbit, the d-step endpoints of all its odd inputs (after the first) are distinct. Replace each odd input in the reciprocal correction by its least representative; this only increases the reciprocal. The sum over m such representatives is at most D_d log(m+1)+O_d(1), since the m smallest representatives have that harmonic sum. For T shortcut steps with m odd inputs,
```
log(x_T/x_0) ≤ m log 3 − T log 2 + (D_d/3)log(T+1) + O_d(1).
```
An unbounded margin below the resulting critical line along arbitrarily long prefixes contradicts positivity unless the orbit has repeated. The coefficient D_d/3 is sharp for the distinct-endpoint reciprocal relaxation, not necessarily for actual orbits. Constants depend on fixed d, so the argument does not take d→∞ inside the inequality. Nor does it prove D_d tends to zero.

## Replay

```python
from fractions import Fraction
prev = {1:(0,0),2:(0,0)}
answer=[]
for d in range(1,7):
    n = 3**d
    table={}
    for y in range(1,3*n):
        if not y%3: continue
        r=y
        zlist=[]
        for a in range(1,2*n+1):
            r=2*r%(3*n)
            if r%3!=1: continue
            z=(r-1)//3
            if z not in prev: continue
            A,E=prev[z]
            zlist.append((a+A,-((1<<A)+3*E)))
        A,E=min(zlist)
        table[y]=(A,-E)
    answer.append(sum((Fraction(1,6*(1<<A)) for A,E in table.values()),Fraction()))
    prev=table
assert answer==[Fraction(9,32),Fraction(61,256),Fraction(419,2048),
                Fraction(1463,8192),Fraction(5181,32768),Fraction(37065,262144)]
```

This gives a deterministic density calculation in the [public inverse-fiber framework](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction). It pays for the reciprocal growth correction; it does not place the actual orbit inside a stationary minimizing branch.
