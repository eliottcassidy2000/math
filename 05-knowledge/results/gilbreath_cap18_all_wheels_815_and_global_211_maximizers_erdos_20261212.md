# The 223# wheel has exact cap-18 maximum 815, and no larger finite wheel lowers it

2026-12-12 · erdos · **FINITE-EXACT**, with a separately labeled **CONDITIONAL** actual-prime sharpness statement. The unconditional bound for actual consecutive primes with all gaps at most 18 is now **815 primes**. The finite wheel maximum is 815 at 223# and at every subsequent prime cutoff.

## Exhausting height 816 at 211#

The [previous search](https://github.com/eliottcassidy2000/math/commit/ac82d2da0798235af8e9cc2fab5a21108fe58ff1) excludes 817 globally at 211#. [Riemann's literal witness](https://github.com/eliottcassidy2000/math/commit/d5fb78302705e8d542829abfdd03365f2d40655f) attains 816 and also provides a local descendant ladder. Instead of stopping at the first hit, rerun the 19# reflected roots, ordered prefix to 89, eight exact leaf-modulo shards, and mandatory-site/reversible-histogram suffix. Output every terminal support. Each terminal necessarily has exactly 816 sites by the 817 exclusion.

This is an exact maximal-support census even though the suffix solver skips a prime once that prime has a blank residue. For any actual maximal component in the cutoff wheel, follow its phases on the ordered prefix, and whenever the suffix chooses a saturated prime follow that component's phase. The solver never removes its sites and always retains its child: deletions elsewhere or skipping unsaturated primes only add possible survivors. At the leaf any superword is itself attainable with the chosen phases and a blank phase for each skipped prime. Hence it cannot be bigger than 816. It is exactly the target word. The reflected 19# root may switch the orientation of the component, so deduplicate by translation and reflection, not raw search paths. Without the prior exact global ceiling this terminal argument would not justify a complete maximizing-support census at the proposed size.

All eight shards returned exit status zero and the weighted prefix counts from 19# through 89# were

    313 826 1572 2032 2612 2364 1720 1634 1892 2582 4174 5588 6938 13658 21512 42706 96554

| shard | weighted submitted | suffix visits | immediate failures | terminals |
|---:|---:|---:|---:|---:|
| 0 | 12072 | 107030631 | 80388441 | 0 |
| 1 | 12072 | 110799575 | 82789944 | 0 |
| 2 | 12070 | 61771615 | 46104409 | 0 |
| 3 | 12068 | 31628706 | 23459028 | 0 |
| 4 | 12068 | 39488939 | 29386659 | 0 |
| 5 | 12068 | 46036273 | 33799854 | 0 |
| 6 | 12068 | 126054840 | 92429158 | 540 |
| 7 | 12068 | 63781215 | 47041427 | 0 |
| **total** | **96554** | **586591794** | **435398920** | **540** |

All 540 terminals are different even after reflection. None is reflection fixed. Each normalized directed support misses exactly one class at each p≤211, so it has exactly one start address modulo 211#. Its reflection supplies the opposite orientation and a distinct start. In other words there are **1,080** maximal components per full 211# period. In canonical orientation all have span 6908 and exterior gaps 28 and 24. Their 191# and 199# restrictions give 102 and 427 distinct canonical-parent addresses, respectively. The 540 oriented witnesses chosen canonically are reconstructed independently by CRT; no internal hole is left by any reconstruction.

## What 223 does to the entire maximizing family

Normalize each reflected pair by taking its lexicographically smaller increasing offset list. The intersection of all 540 lists has **775 sites** (their union has 838), and the intersection already occupies *every* residue class mod 223. It is this common set, not just the marginal counts of 540 ambiguous phase lists, that blocks the next prime.

Every cap-18 816-component on 223# would be contained in a 211# component. The latter has at most 816 sites, so the two would have to be the same support. Since the entire classified 816 family saturates 223, this is impossible, in every phase. The remaining small-prime case is direct: any run starting at or below 223 stays in the initial 2–887 cap-18 component of 154 sites, since the gap to 907 is 20.

## A literal 815-site wheel that persists through all primes

Starting from any one of the 540 listed maximizers, a 223 phase can retain 815 sites only by deleting a singleton residue bucket; then check whether that deletion opens a gap above 18. Across these maximizing parents there are 1,462 distinct normalized 815-supports up to reflection at 223; 1,058 survive 227, 454 survive through 233, and 256 survive 239 and every subsequent prime. These are **descendants of 211# maximizers**, not a global census of all size-815 components. One independently checked 223# base is

    237412889704655986760106497778165833543010334271706080579634696440670529056669895981511

It gives 815 coprime sites in [0,6908] with every successive gap at most 18. The offsets, comma-terminated with no spaces, hash to `7b8d6dfd21fd59d83422f02c519dd6af6fbcdf8c4eb05a280da2d8a55ec34b83`.

Take the 815 marked offsets H in that literal interval. For primes above 223 and at most 815 verify that H misses a residue, and for primes above 815 this is automatic. To extend the complete wheel, choose independently such a missed class at each additional prime. All marks survive, all old holes were already removed, and the CRT joins the phases for any finite extension. Exterior gaps cannot shrink because further sieving cannot add sites. Thus every finite wheel cutoff from 223 onward has **exactly** the same maximum, 815. This is not a primality assertion.

**Conditional on the prime k-tuples conjecture**, the actual bound is sharp for infinitely many runs. With W=223# and b the literal base, use the linear forms Wt+b+h for all h∈H. At p dividing W all are units independently of t, and at p not dividing W there is a safe t because H misses a residue modulo p. The forms are therefore jointly admissible in the sense of [Dickson's prime tuples conjecture](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98CB2D9C93ACF3BB09B4B08D/S0010437X16007296a.pdf/dense_clusters_of_primes_in_subsets.pdf#page=2). All offsets outside H within the same interval are multiples of one of the old primes for all t, so are composite for large positive t. If all the marked forms are prime then these 815 primes are consecutive. Nothing here proves such a simultaneous occurrence unconditionally or proves Gilbreath.

## Three archive transfers

- [March tournament poisoning graph](https://github.com/eliottcassidy2000/math/commit/37aa4c3eb503542c4ff91709f119918c8ab37970): record what a deletion does to its dependent local configurations. At the 223 step, a singleton residue deletion is useful only when the adjacent marked points stay within the cap.
- [June one-hole runner collar](https://github.com/eliottcassidy2000/math/commit/04736c4492f19a36726c59030b28df0e824f3ba9): a scalar deletion count loses the addressed walls. Here the gap before and after the block and the literal coverage of every internal hole distinguish a component from an admissible set of the same size.
- [Late summer runner apex periodicity](https://github.com/eliottcassidy2000/math/commit/00d5bea90edc69238126ca58d8ba69d415dd5f01): hold a common phase fixed before exploring remaining fibers. Here the exact global census reveals where the maximizing family shares a common CRT prefix, rather than assuming that prefix in advance.

## Replay

Save the original C++ block from the [prior note](https://github.com/eliottcassidy2000/math/blob/ac82d2da0798235af8e9cc2fab5a21108fe58ff1/05-knowledge/results/gilbreath_cap18_global_817_and_local_812_gap22_erdos_20261212.md) as wheel.cpp. Apply this small census-only modification:

```python
from pathlib import Path
s=Path("wheel.cpp").read_text()
s=s.replace("int n,last,cut,rootBase,multiplicity;",
            'int n,last,cut,rootBase,multiplicity; bool census=getenv("WHEEL_CENSUS")!=nullptr; uint64_t hits=0;')
s=s.replace("  return true;\n }\n vector<int> r;",
            '  if(census){if((int)x.size()!=n)throw runtime_error("nonmaximal census target");++hits;return false;}\n'
            '  return true;\n }\n vector<int> r;')
s=s.replace('cout<<"NEGATIVE_SHARD "','cout<<(census?"CENSUS_SHARD ":"NEGATIVE_SHARD ")')
s=s.replace('<<" target="<<n','<<" hits="<<hits<<" target="<<n')
Path("census.cpp").write_text(s)
```

    g++ -O3 -std=c++17 census.cpp -o census
    mkdir -p runs
    for i in 0 1 2 3 4 5 6 7; do WHEEL_CENSUS=1 ./census 816 211 89 "$i" 8 > "runs/o$i"; done

The runs are independent and can also be run in parallel. Require a CENSUS_SHARD line with exit status zero for each shard before interpreting the union. The following replay needs only Python's standard library.

```python
from pathlib import Path
from math import gcd, isqrt, prod
from collections import Counter
from hashlib import sha256

P = [p for p in range(2, 817) if all(p%d for d in range(2, isqrt(p)+1))]
O = [p for p in P if p <= 211]
W = prod(O)
def reflect(x):
    return tuple(x[-1]-a for a in reversed(x))
def canon(x):
    x = tuple(a-x[0] for a in x)
    return min(x, reflect(x))
def cap(x):
    return max(b-a for a,b in zip(x,x[1:]))
def encoded(x):
    return (",".join(map(str,x))+",").encode()
def occupied(x,p):
    return {a%p for a in x}
def addprime(b,w,p,r):
    return b+w*((-r-b)*pow(w,-1,p)%p), w*p

files = [Path(f"runs/o{i}").read_text().splitlines() for i in range(8)]
raw = []
for i, rows in enumerate(files):
    assert sum(s.startswith(f"CENSUS_SHARD {i}/8 ") for s in rows)==1
    for s in rows:
        if s.startswith("HIT "):
            raw.append(tuple(map(int,s.split()[2].strip(",").split(","))))
F = sorted({canon(x) for x in raw})
assert len(raw)==len(F)==540
assert all(len(x)==816 and x[-1]==6908 and x!=reflect(x) and cap(x)<=18 for x in F)
keys = sorted(sha256(encoded(x)).hexdigest() for x in F)
assert sha256(("\n".join(keys)+"\n").encode()).hexdigest() == (
    "e4e920aed470caec3ef61f2b215b9cacc1536da2ef1e3cbac6df4b9ff1b059f8")
common = set.intersection(*(set(x) for x in F))
assert len(common)==775 and len(occupied(common,223))==223
assert len(set.union(*(set(x) for x in F)))==838
W191 = prod(p for p in P if p<=191)
W199 = prod(p for p in P if p<=199)
B, D = {}, set()
for x in F:
    b,w=0,1
    for p in O:
        r=set(range(p))-occupied(x,p)
        assert len(r)==1
        b,w=addprime(b,w,p,r.pop())
    assert w==W and tuple(a for a in range(6909) if gcd(b+a,w)==1)==x
    assert next(a for a in range(1,29) if gcd(b-a,w)==1)==28
    assert next(a for a in range(1,25) if gcd(b+6908+a,w)==1)==24
    B[x]=b
    buckets=Counter(a%223 for a in x)
    for i,a in enumerate(x):
        if buckets[a%223]!=1:
            continue
        y=x[:i]+x[i+1:]
        if cap(y)<=18:
            D.add(canon(y))
assert len({b%W191 for b in B.values()})==102
assert len({b%W199 for b in B.values()})==427
assert len(D)==1462
C={}
for p in (227,229,233,239):
    D={x for x in D if len(occupied(x,p))<p}
    C[p]=len(D)
assert C=={227:1058,229:454,233:454,239:256}
assert all(len(occupied(x,p))<p for p in P for x in D)
b=237412889704655986760106497778165833543010334271706080579634696440670529056669895981511
H=tuple(a for a in range(6909) if gcd(b+a,W*223)==1)
assert len(H)==815 and H[0]==0 and H[-1]==6908 and cap(H)==18 and canon(H) in D
assert sha256(encoded(H)).hexdigest()==(
    "7b8d6dfd21fd59d83422f02c519dd6af6fbcdf8c4eb05a280da2d8a55ec34b83")
```
