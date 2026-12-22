# The exact cost of XOR-linear checksums for the 1440 phase witness

This compares the [11-symbol one-error checksum](https://github.com/eliottcassidy2000/math/blob/8f2de53f958504504c59ae3565e3ec2d1c622750/research/gilbreath-1440-wrong-phase-trusted-11-symbol-checksum.md) and [52-symbol two-error checksum](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/research/gilbreath-1440-two-wrong-phases-exact-52-symbols.md) with a requirement that the trusted checksum be an XOR-linear map of the seven switch bits. Read the same six phases once; let d=2t+e, where t is the error budget and e the announced erasure budget. The exact linear spectrum is:

| d | Minimum linear alphabet | One kernel basis (integer XOR masks) |
|---:|---:|---|
| 1 | 4 | 3,5,9,17,65 |
| 2 | 16 | 7,25,74 |
| 3 | 32 | 15,83 |
| 4 | 64 | 31 |
| 5 | 64 | 95 |
| 6 | 128 | empty |

In particular, two wrong reads cost 64 symbols under an XOR-linear requirement but only 52 without it. Adding an erasure closes that gap. The smaller nonlinear alphabets at d=1 and d=2 are respectively 3 and 11.

For two words to share a checksum, every pair of their successful six-phase tapes must have Hamming distance greater than d. If the checksum is linear, any nonzero displacement in its kernel occurs in every coset. Thus a kernel is valid exactly when each of its nonzero masks is universally compatible, meaning the minimum distance between w and w XOR mask exceeds d for all w. Conversely the quotient by any such subspace is an XOR-linear checksum. For d=1 the eight forbidden offsets contain the seven standard basis vectors as well as the XOR of bits 1 and 5. Those three offsets force three nonzero distinct images across a two-bit plane, so at least two output bits are needed, and two suffice by the displayed kernel.

## Exact replay for all budgets

Use the six-coordinate successful tape sets M[w] reconstructed in the linked eleven-symbol proof. Enumerate subspaces by extending their basis with a universally compatible mask x; the new coset consists of x XOR u for u in the old subspace. Every nontrivial subspace can be reached under the increasing-maximum restriction used here: remove the largest pivot by intersecting with the hyperplane where that highest occupied bit is zero, then extend by any vector with that bit set. Repeating yields an increasing chain of maxima. The memo set removes repeated subspaces.

```python
from collections import Counter
Ds=[[min(sum(a!=b for a,b in zip(q,r)) for q in M[w] for r in M[v])
     for v in range(128)] for w in range(128)]
wanted=[(119,32),(94,8),(54,4),(19,2),(3,2),(0,1)]
for d,(n,best) in enumerate(wanted,1):
    A={x for x in range(1,128) if all(Ds[w][w^x]>d for w in range(128))}
    seen={(0,)}
    queue=[(0,)]
    while queue:
        S=queue.pop()
        for x in A:
            if x>S[-1] and all((x^y) in A for y in S):
                T=tuple(sorted((*S,*(x^y for y in S))))
                if T not in seen:
                    seen.add(T)
                    queue.append(T)
    assert (len(A),max(map(len,seen)))==(n,best)
```

In particular d=4 allows 19 universally compatible offsets but no three offsets of the form a,b,a XOR b. This is the obstruction to a two-dimensional kernel. It is a different statement from whether individual words form compatible triples; those triples are precisely what improve the nonlinear result. This comparison concerns only the displayed witness and makes no primality claim.
