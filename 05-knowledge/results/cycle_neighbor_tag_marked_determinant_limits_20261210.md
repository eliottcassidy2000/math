# Neighbor tags postpone, but do not remove, full cycle determinant collisions

Dec 10, 2026. After the [first non-complement collision](https://github.com/eliottcassidy2000/math/commit/54e51a6ad6e0b3a5bc491020289dfa59bfc2f3f2), ask how much an unrooted, reflection-invariant local report can recover. [Gauss's radius-two tag](https://github.com/eliottcassidy2000/math/commit/19dc5db13eb22ece0ab12e0583db8324b1bacfd0) separates the first pair. A still cheaper rule works on all pairs through length 16, but its exact first failures are as follows:

| Observation at each marked vertex | First non-dihedral masks with the same full polynomial |
|---|---|
| No tag; one common weight | 12 |
| One bit: is at least one adjacent vertex marked? | 17 |
| Three independent classes: exactly 0, 1, or 2 marked neighbors | 18 |

Only marked vertices receive tags; blanks have diagonal \(x\). “Full polynomial” retains an independent diagonal variable for every tag class, not just a fixed numerical specialization. Thus every same-class gadget attachment, even with three different finite rooted gadgets, still fails on the length-18 examples. This does not contradict recovery with two independently designated ports or with a tag rule that also reads blank vertices.

An OR-tag collision at 17 is
\[
 \{0,2,3,4,7,9,10,13\},\quad
 \{0,2,3,6,8,9,10,13\}.
\]
It is the only OR collision through 17; the same-radius AND rule distinguishes this pair, so radius alone isn't the issue. A full three-class collision at 18 is
\[
 \{0,3,5,9,11,14\},\quad \{0,2,6,9,11,14\}.
\]
The six marks in each are all isolated, so that particular pair uses a single class. **There are also genuine multicolor survivors**, for example
\[
 \{0,1,3,5,6,8,11,12,14\},\quad
 \{0,1,3,6,7,9,11,12,14\}.
\]
Both have three isolated marks and six marks with exactly one marked neighbor. The exact scan finds four full three-class collisions at 18.

## Exact replay

The untagged polynomial is a specialization of every tagged one, so first screen the sparse set of exact untagged collisions on dihedral orbit representatives. A modular evaluation only discards unequal candidates; all survivors are tested by bounded integer Kronecker encoding. The trace of the transfer product minus 2 is the cyclic continuant. As in the earlier collision replay, any coefficient has absolute value at most \(2^{2n+2}\), by choosing diagonal sources and a matching, or one of the two full cycle orientations. Use base \(2^{2n+6}\) to compare encoded polynomials exactly, and exponent radix \(n+1\) to keep distinct monomials in distinct digits.

```python
from collections import defaultdict

def bit(w,n,j): return (w>>(j%n))&1

def orbit(w,n):
    v=int(f"{w:0{n}b}"[::-1],2)
    result=set()
    for _ in range(n):
        result.update((w,v))
        w=(w>>1)|((w&1)<<(n-1))
        v=(v>>1)|((v&1)<<(n-1))
    return result

def det(w,n,x,t,mode,mod=None):
    a,b,c,d=1,0,0,1
    for j in range(n):
        k=bit(w,n,j)
        if k:
            z=bit(w,n,j-1)+bit(w,n,j+1)
            k=1+((z>0) if mode=="OR" else (z==2) if mode=="AND" else z if mode=="full" else 0)
        h=x+t[k]
        a,b,c,d=h*a-c,h*b-d,a,b
        if mod: a,b,c,d=(v%mod for v in (a,b,c,d))
    return (a+d-2)%mod if mod else a+d-2

def exact(w,n,mode):
    B=2**(2*n+6)
    t=[0]+[B**((n+1)**j) for j in range(1,4)]
    return det(w,n,B,t,mode)

for n in range(3,19):
    seen=set()
    buckets=defaultdict(list)
    hits=[]
    for w in range(1<<n):
        if w in seen: continue
        seen.update(orbit(w,n))
        key=det(w,n,7,[0,11],"none",1000000007)
        for v in buckets[key]:
            if exact(v,n,"none")==exact(w,n,"none"): hits.append((v,w))
        buckets[key].append(w)
    hits_or=[(v,w) for v,w in hits if exact(v,n,"OR")==exact(w,n,"OR")]
    hits_full=[(v,w) for v,w in hits if exact(v,n,"full")==exact(w,n,"full")]
    if n<17: assert not hits_or
    if n<18: assert not hits_full
    if n==17:
        assert hits_or==[(9885,10061)]
        assert exact(9885,n,"AND")!=exact(10061,n,"AND")
    if n==18:
        assert hits_full==[(18985,19013),(22891,23243),(38491,38603),(44211,44235)]
```

Equality of the tagged polynomial survives substitution of the appropriate rooted graph Schur-complement ratios in the independent variables and multiplication by the gadget determinant factors. The counts of each tag class agree because the coefficient of \(x^{n-1}\) records all class sizes. For pendant trees the unmarked Ihara zeta also agrees, since no nonbacktracking cycle visits the attachments.

## Archive transfers

- [Schur census for marked wild breaks](https://github.com/eliottcassidy2000/math/commit/5edfbefcd30a34b74f2801ce4086b352956c963b) suggested treating assigned local types as independent parameters before specializing attachment weights.
- [Early Ihara tests and invariant loss](https://github.com/eliottcassidy2000/math/commit/7b2b6cc8a1d0926568c8da8bc8dc45fc1c05d464) suggested checking explicitly whether surviving equality applies to the entire adjacency polynomial in addition to the weaker nonbacktracking readout.
- [Context-adaptive coding](https://github.com/eliottcassidy2000/math/commit/ca2504b29812f3d8f001503dbd8c0c2c6211eee4) suggested comparing two distinct one-bit coarsenings of the same three-valued context, which exposes the OR-versus-AND distinction at 17.
