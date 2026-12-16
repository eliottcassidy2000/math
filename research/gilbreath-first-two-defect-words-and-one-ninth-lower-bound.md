# The first words forcing two larger differences have length 20

The [universal sparse-defect repair](https://github.com/eliottcassidy2000/math/blob/4705bc47b4b98f428cff0f3b64aa6ebf5c7ad8ad/research/gilbreath-wheel-universal-sparse-defect-repair.md) left a 1/10 to 1/4 bracket on worst-case repair density. The lower coefficient improves to **1/9**. There are no two-defect obstructions below 20 vertices when the gap cap is unrestricted; at length 20 there are exactly six, already witnessed at prime 5. The three beginning with 1 are

    12121212112212121212
    12121212211221212121
    12211212121212122112

The others are letter swaps. This holds for both common absolute difference residues c=1 and c=2, with a defect meaning a magnitude above c.

## One-hinge test, exact and with no height cap

For an eligible word w (no constant triple) the residues of the half-gaps mod 3 determine the sign of every difference once c is fixed. Temporarily fix every magnitude to c. At a given odd prime p>3, let L_j be the set of nonzero point residues attainable at vertex j by such a valid prefix; let R_j do the same from the suffix, propagated backwards. A hinge at vertex j (1≤j≤n−2 with zero-based vertices) frees the difference of the gaps incident at that vertex modulo p, leaving their required sign and residue mod 3. Therefore the hinge is feasible at p exactly when L_j∩R_j is nonempty. The **same** j must work at all primes, but the gap states on the two incident edges need not match. CRT glues the starting point and the separately prescribed signed difference magnitude at the common hinge; its magnitude can be made strictly larger than c. The initial actual gap can then be chosen sufficiently large in its allowed class so all gaps are positive. No cap was imposed.

It suffices to test 5 and 7 for n≤20. For p≥11 and n≤20 the [affine phase bound](https://github.com/eliottcassidy2000/abstract-structures/blob/aedd6699756f00a087bf87a7cd9bf4bd1f8fc1db/concepts/guarded-computation/gilbreath-wheel-redei-affine-phase-budget.md) ensures phases for any fixed correction tape (take hinge change zero mod p). For p>n admissibility is automatic. For c=2 all local checks have the same existence answer as c=1 on the letter-swapped word, by scaling by the inverse of 2 mod each odd tested prime. Negating positions and gaps mod each p preserves admissibility and swaps letters, so testing c=1 and initial letter 1 suffices. This is an unrestricted-height statement; negating residues is not asserted to preserve bounded positive-gap caps.

The entire shortest-length computation is below. In each of the three exceptions two hinges really suffice: take vertices (1,9), (1,10), (1,10) respectively. For each pair and prime 5 or 7 we checked the segment endpoint relations from all nonzero starting points and all starting gaps. Their composition is nonempty. At other primes the affine bound applies. Independent lifts exist for both c by the same scaling argument.

```python
def words(n, w=(1,)):
    if len(w)==n:
        yield w
    else:
        for a in (1,2):
            if w[-2:]!=(a,a):
                yield from words(n,w+(a,))
def local(w,p):
    n=len(w)
    r=[2*(b-a)%3 for a,b in zip(w,w[1:])]
    d=[1 if (b-a)%3==1 else -1 for a,b in zip(r,r[1:])]
    L=[set() for _ in w]
    R=[set() for _ in w]
    for a in range(1,p):
        for g in range(p):
            x,h=a,g
            for i in range(n-1):
                x=(x+2*h)%p
                if not x: break
                L[i+1].add(x)
                if i<n-2: h=(h+d[i])%p
            x,h=a,g
            for i in range(n-2,-1,-1):
                x=(x-2*h)%p
                if not x: break
                R[i].add(x)
                if i: h=(h-d[i-1])%p
    return {i for i in range(1,n-1) if L[i]&R[i]}
for n in range(3,21):
    bad=[]
    for w in words(n):
        if not local(w,5)&local(w,7):
            bad.append(''.join(map(str,w)))
    if n<20: assert not bad
    else: assert bad==[
        '12121212112212121212',
        '12121212211221212121',
        '12211212121212122112']
    assert all(not local(tuple(map(int,w)),5) for w in bad)
```

## Repetition buys the stronger lower bound

The first obstruction begins and ends in 12. Glue successive copies on those two letters. The result still has no constant triple. Their internal hinge locations are disjoint because the overlap consists of two vertices, not three. Each copy costs at least two defects even if the full tape outside it is arbitrary and even with no gap cap. Thus for n=18k+2 vertices one needs ≥2k defects, and by extending the final segment admissibly the lower bound is at least 2 floor((n−2)/18) for all n≥20.

Archive mechanisms: [Ferrers CRT cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-residue-crt-splits-matched-cuts.md) help distinguish the fixed common hinge from place-dependent phases; [shared crown budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crown-shared-high-low-shadow-budget.md) suggest intersecting sets of named hinge locations, not just comparing their sizes; [acyclic fold chambers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/acyclic-fold-chambers-triangle-and-long-cycle-gluing.md) separate the fixed signed template from the freedom in integer magnitudes. The result is a wheel obstruction in a relaxed offset model. It does not assert that these words occur on consecutive primes or bound their actual run lengths.
