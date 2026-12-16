# The next two-word cycle gap is 38, not 30: the exact nine-cut interval

For the fixed pooled one-false-report model, every cycle of length **21 through 40** has minimum **nine** cuts except **38**, which needs **ten**. This uses the existing classification of small binary codes and an exact computation of the additional cycle-closure condition. It is not a new classification of nonlinear codes, and the 38 lower bound here uses that external census.

The equivalence is as in the [projective 30-cycle construction](https://github.com/eliottcassidy2000/math/blob/9fc23e418bb33c7917248fe33d57181999dad135/research/pooled-cycle-thirty-projective-steiner-packet.md): edge signatures must have distance at least three and XOR zero. Distinct nonzero columns are checked separately and yield actual pooled cuts by prefix XOR. The [small-code data of Östergård, Baicheva and Kolev](https://users.aalto.fi/~pat/72.html) are the primary input. The exact distance-three capacities for eight and nine bits are 20 and 40; equivalently parity extension gives the distance-four bounds 20 and 40 at lengths nine and ten, respectively, in the [published bounds table maintained by Brouwer](https://aeb.win.tue.nl/codes/binary-1.html). Thus eight cuts never suffice in the stated interval.

## The genuine exception

The primary catalogue contains 58 equivalence classes of binary length-nine, size-38, distance-three codes. Direct post-processing gives this distribution for the Hamming weight of their XOR:

| XOR weight | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| Classes | 9 | 12 | 14 | 8 | 7 | 4 | 4 |

None has zero XOR. This is an invariant of equivalence at even cardinality: permuting coordinates cannot make a nonzero vector zero, and translating every word adds the translating vector an even number of times. The conclusion therefore forbids **all** nine-cut banks, not just deletion of two words of one 40-book. The obstruction is analogous to the earlier [perfect-Hamming two-word hole](https://github.com/eliottcassidy2000/math/blob/b930e8d5adce7f092a5634f25797417356268275/research/pooled-cycle-perfect-hamming-two-word-hole.md) but does not use perfect packing.

For the ten-cut upper bound, take the binary linear length-ten kernel with distinct nonzero syndrome columns 1 through 10 written on four bits. Distance is at least three. Choose independent kernel vectors (a,b,c,d). Take the two triples ({a,b,a+b}), ({c,d,c+d}) and eight cosets of (langle a,bangle) disjoint from those triples. Each triple and each whole two-dimensional coset has XOR zero. There are sixteen cosets and the triples occupy at most four, leaving enough choices. The concrete selection below verifies distinct nonzero columns as well.

## The rest of the interval

The unique catalogued length-nine size-40 code is closed and has twenty ones in every column. A subset dynamic program whose state is (chosen cardinality, running XOR) finds closed subsets of this one book for **every size from 21 to 40 except 38**. The explicit certificates obtained by backtracking have nine distinct nonzero columns. The gap at 38 is the only nonattainment anywhere in the interval.

For sizes 39 and 40 the exact peak support is **20**, and exact total support **180**, at width nine. At size 40 the claim follows from the single representative and invariance of its balanced columns. At size 39 there are three classes, and an odd-size code has precisely one translation that closes it: translate by its XOR. In each of the three representatives that translation gives twenty ones in all nine columns, so this statistic is forced. The classification, not the subset dynamic program alone, supplies these support lower bounds.

The extended comparison is now exact from 17 to 40: eight through 20, nine through 40 except for the ten-cut 38. In particular the two-word gap recurs away from perfect Hamming lengths. No arithmetic or Collatz read is inferred merely from the pooled realization.

## Reproducible post-processing

Save the authors' [38-word](https://users.aalto.fi/~pat/opt/38.txt), [39-word](https://users.aalto.fi/~pat/opt/39.txt), and [40-word](https://users.aalto.fi/~pat/opt/40.txt) tables as 38.txt, 39.txt and 40.txt beside the following script. It uses no optimizer. It verifies distances in the supplied representatives and does not try to re-establish the completeness of the authors' classification.

```python
from pathlib import Path
from itertools import combinations
from collections import Counter
from functools import reduce
from operator import xor

def read(L, expected):
    n = list(map(int, Path(f"{L}.txt").read_text().split()))
    assert n[:2] == [expected, 9] and len(n) == 2 + expected * (L+1)
    out = []
    for j in range(2, len(n), L+1):
        assert n[j] == L
        A = n[j+1:j+1+L]
        assert len(set(A)) == L and all(0 <= x < 512 for x in A)
        assert all((x^y).bit_count() >= 3 for x,y in combinations(A,2))
        out.append(A)
    return out
def sx(A): return reduce(xor, A, 0)
def widths(A,b): return [sum(x>>i&1 for x in A) for i in range(b)]
def bank(A,b):
    assert sx(A) == 0 and len(set(A)) == len(A)
    assert all((x^y).bit_count() >= 3 for x,y in combinations(A,2))
    C = [tuple(x>>i&1 for x in A) for i in range(b)]
    assert len(set(C)) == b and all(any(w) for w in C)

H38 = Counter(sx(A).bit_count() for A in read(38,58))
assert H38 == {3:9,4:12,5:14,6:8,7:7,8:4,9:4}
for A in read(39,3):
    D = [x^sx(A) for x in A]
    bank(D,9)
    assert widths(D,9) == [20]*9
C, = read(40,1)
bank(C,9)
assert widths(C,9) == [20]*9
rows = [dict() for _ in range(41)]
rows[0][0] = ()
for w in C:
    for l in range(40,0,-1):
        for x,V in rows[l-1].items():
            rows[l].setdefault(x^w, V+(w,))
for l in range(21,41):
    if l == 38: assert 0 not in rows[l]
    else: bank(rows[l][0],9)

def syndrome(w): return sx([i+1 for i in range(10) if w>>i&1])
H = [w for w in range(1<<10) if syndrome(w)==0]
a,b,c,d = 7,25,42,75
U = {0,a,b,a^b}
seed = {a,b,a^b,c,d,c^d}
assert seed <= set(H) and U <= set(H) and len(seed)==6
cosets = [{w^u for u in U} for w in H if w == min(w^u for u in U)
          and not any(w^u in seed for u in U)]
X = sorted(seed.union(*cosets[:8]))
assert len(X) == 38
bank(X,10)

```
