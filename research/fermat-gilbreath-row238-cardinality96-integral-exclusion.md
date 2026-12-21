# The rephased row-238 fence needs at least 97 paid residue classes

The [fractional cost 95.63035](https://github.com/eliottcassidy2000/math/blob/1f1bbbd88a42011979428671689ad05d58d48f4a/research/gilbreath-row238-prime-fence-exact-fractional-thresholds.md) means common weights cannot exclude budget 96 in this relaxation. Euler's [cap-599 exclusion](https://github.com/eliottcassidy2000/math/blob/273ec634fc91d64be22454fd64e915b0457f5148/research/euler-gilbreath-row238-integral-cap599-exclusion.md) uses an actual choice at prime 47. The same dichotomy, but with a per-class price in the dual, excludes **96 paid primes without any prime cap**. Together with Hadamard's [110-prime witness](https://github.com/eliottcassidy2000/math/blob/b7ea87f1e7f44a1e1748c0c3fe3d2827d72c94be/research/hadamard-gilbreath-row238-rephased-111-prime-fence.md), the unrestricted rephased cardinality is between **97 and 110** at this snapshot. The maximum-prime cap is a separate optimization.

## Exact weighted price with unbounded primes

Fix a branch r∈{18,35} at prime 47. These are the only two usable nonempty classes there, and omitting 47 is allowed in both branches. Give each of the 515 holes a nonnegative integer weight w(u); write W for the total and L for the largest weight. Pick a nonnegative integer class price z≥L. For each p let M_p be the maximum total weight of a legal residue class modulo p; at 47 use only r. Legality means that no marked offset is in the class.

Four retained singleton channels contribute at most 4L and the three free rephaseable channels contribute at most M_61+M_71+M_809. A paid class of weight M pays one price z and gives an excess at most max(M−z,0). With at most 96 such classes, the total weight that can be covered is at most
```
4L + M_61 + M_71 + M_809 + 96z
   + sum over new p ≤ 4482 of max(M_p − z, 0).
```
Double coverage can only decrease the covered weight. A new prime above 4482 can place at most one hole in a class, since 4482 is the entire interval diameter; it contributes no excess. Thus the finite sum is valid with no cap on actual extra primes, even for an arbitrary collection of fresh singleton channels.

The [integer certificates](https://github.com/eliottcassidy2000/math/blob/c40158a535ab02c4ad458369f77061e4e546d590/research/data/fermat-row238-cardinality96-two-branch-integer-duals.json) give:

| 47 branch | class price z | required W | maximum capacity | strict deficit |
|---:|---:|---:|---:|---:|
|18|19,497,196|2,496,774,280|2,488,624,051|8,150,229|
|35|19,655,765|2,528,733,288|2,518,939,874|9,793,414|

The weights were found by linear optimization and rounded; only the exact arithmetic below enters the proof. The two strict inequalities exhaust integral branch choices. In either branch the class price operates on the global budget; it does not force exhaustion of that budget or force the use of 47.

## Solver-free replay

Save the linked JSON as `fermat-row238-cardinality96-two-branch-integer-duals.json` and run:

```python
from math import isqrt
import json
D=json.load(open("fermat-row238-cardinality96-two-branch-integer-duals.json"))
Q=set(D["marked"])
x=D["origin"]
U=[u for u in range(0,4483,2) if u not in Q
   and all((x+u)%p for p in D["rigid"])]
assert len(Q)==240 and len(U)==515 and U==D["holes"]
assert {u%47 for u in U}-{q%47 for q in Q}=={18,35}
assert {e["branches"]["47"][0] for e in D["leaves"]}=={18,35}
old=set(D["retained_primes"])
free={61,71,809}
assert D["proposed_paid_budget"]==96 and D["old_singleton_count"]==4
def prime(p):
    return p>=2 and all(p%i for i in range(2,isqrt(p)+1))
paid=[p for p in range(2,4483) if prime(p) and p not in old]
for e in D["leaves"]:
    r,w,z=e["branches"]["47"][0],e["w"],e["z"]
    assert len(w)==len(U) and 0<=min(w)<=max(w)<=z
    def M(p):
        banned={q%p for q in Q}
        mass=[0]*p
        for u,a in zip(U,w):
            if u%p not in banned: mass[u%p]+=a
        return mass[r] if p==47 else max(mass)
    upper=4*max(w)+sum(M(p) for p in free)+96*z
    upper+=sum(max(M(p)-z,0) for p in paid)
    assert (sum(w),upper)==(e["required"],e["capacity"])
    assert upper<sum(w)
    print(r,sum(w)-upper)
```

**Reusable distinction.** Conditioning on one named choice does not merely improve a linear combination of the old common weights; it replaces one mixed coordinate by an exact disjunction. The class-price term makes the same branch proof address a cardinality constraint rather than a cap. This finite fence controls compositeness of interlopers only. It does not show that the marked 240 sites are consecutive primes.

## Companion: cap 607 is also impossible, by sixteen separate leaves

[Lagrange's residue screen](https://github.com/eliottcassidy2000/math/blob/398e49e5e02a31af18cdc40a0d0ac009f83f348c/research/lagrange-gilbreath-row238-cap601-conditional-overlap-screen.md) reuses cap-601 weights to cut some cap-607 options. Using a fresh objective and branching further closes all cap-607 options. The [cap tree and integer weights](https://github.com/eliottcassidy2000/math/blob/80f705beca88860833f6203eb06a122014ce7ebc/research/data/fermat-row238-cap607-branch-duals.json) have 14 internal splits and 16 leaves, with minimum positive integer deficit 113,743. Every split lists all nonempty legal classes of its chosen prime; a missing test can be modeled by any listed class because only an upper bound on weight is taken. The cited Hardy witness at cap 677 therefore gives the cap bracket **613–677** independently of the **97–110** unrestricted cardinality bracket.

At each leaf use z=0 and allow all p through 607; the fresh non-capped cardinality price is not used. This verifies that tree in standard Python, with the previous replay's prime function:
```python
import json
D=json.load(open("fermat-row238-cap607-branch-duals.json"))
Q,U,x=set(D["marked"]),D["holes"],D["origin"]
assert len(Q)==240 and len(U)==515 and D["cap"]==607
assert U==[u for u in range(0,4483,2) if u not in Q
           and all((x+u)%p for p in D["rigid"])]
P=set(D["free"]) | {p for p in range(2,608) if prime(p) and p not in D["base"]}
ban={p:{q%p for q in Q} for p in P}
def check(node, ctx):
    if "w" in node:
        w=node["w"]
        assert len(w)==len(U) and min(w)>=0 and all(isinstance(a,int) for a in w)
        up=4*max(w)
        for p in P:
            mass=[0]*p
            for u,a in zip(U,w):
                if u%p not in ban[p]:mass[u%p]+=a
            up+=mass[ctx[p]] if p in ctx else max(mass)
        assert (sum(w),up)==(node["required"],node["capacity"])
        assert sum(w)>up
        return [sum(w)-up]
    assert len(node)==1
    p=int(next(iter(node))); child=node[str(p)]
    assert p in P and p not in ctx
    residues={u%p for u in U}-ban[p]
    assert set(map(int,child))==residues and residues
    return [d for r in residues for d in check(child[str(r)],{**ctx,p:r})]
delta=check(D["tree"],{})
assert len(delta)==16 and min(delta)==113743
```
