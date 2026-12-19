# Every cap-ten hot single-site switch beyond 33 gaps has four admissible states

The two 46-gap frontier words were first related by [Nemenyi's silent edit](https://github.com/eliottcassidy2000/math/blob/9e29d8072660511c16786f7b3f3d72d8f59e4ff2/research/nemenyi-gilbreath-cap-ten-frontier-four-admissible-words.md). [Parmenides's four-state result](https://github.com/eliottcassidy2000/abstract-structures/blob/b21a2bf0fdbba721d6c54aecd18e10d21688ddd2/concepts/local-update-global-read/gilbreath-silent-vertex-four-states-exact-adjacency-price.md) found all four occupancy choices with an optimal adjacency fence for that case. This expands the test from the two longest words to all 924 oriented admissible hot words of more than 33 gaps from the [extinction census](./cauchy-gilbreath-cap-ten-complete-extinction-strata.md). All claims below are exact finite counts or consequences of CRT, not prime witnesses.

## Result

Normalize the left endpoint to zero. A switch is an unordered pair of distinct hot words of the same length and span whose prime-offset sets differ by one interior offset on each side. The common part, retaining both endpoints, is the core. This gives exactly **1,154 oriented switches** (reflection is not quotiented). Every switch moves one site by four, across no other site. Every switch has all four states admissible: neither site, one site only, the other only, both. And the hot indicator of the terminal integer apex is **exactly XOR** of the two occupancy bits across all 1,154 switches:

- Each of the one-site states has apex 2 by the construction of the census.
- Neither-site and both-site apices, respectively, are (0,0) in 710 cases, (0,1) in 210, (1,0) in 184, and (1,1) in 50.

The distinction here is exact equality of *integer rows* for the one-site states, not only their parity. In 108 switches the rows first coincide at depth 3. The other merge depths, with counts, are 1:14; 5:6; 7:348; 8:4; 9:52; 10:52; 11:354; 13:204; 33:4; 34:2; 36:6. The maximum merge depth is 36 on 37-gap words, so the first agreeing row is then just the apex. For example the two half-gap words

    2345454354531234515154515154321545454
    2345454354351234515154515154321545454

are strings of single-digit half-gaps and replace offset 88 with 84; their both-site and neither-site apices are 0. There are only two switches with 46 gaps, the original pair and its reverse; their occupancy-ordered apices (neither, first only, second only, both) are (1,2,2,0).

Every four-state joint admissibility check above implies the existence of a compositeness fence for each chosen state, without claiming the optimized cost for all switches. For a mode, give every excluded interior offset a distinct prime larger than the enclosing span and force it to be zero mod that prime. No designated endpoint shares its residue at that prime. CRT then combines these congruences. At primes dividing the progression modulus no endpoint form is identically zero; at all other primes the offsets still omit a class by the admissibility check. Dickson would be enough to realize each resulting set of endpoint forms. Insertion or removal changes the number of gaps, and the neither-site state need not stay under cap ten; all four apices were computed without assuming a common width or that cap for the neither-site state.

## Replay on the complete extinction catalog

In the linked census, emit each word at the point it first passes the "extra" wheel, just before tallying. Its `seen` filter already deduplicates by oriented word at each extinction depth; the first-extinction condition makes different strata disjoint. Put the resulting strings in `words`. The code below needs no offset data from elsewhere.

```js
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const P=Array.from({length:67},(_,i)=>i+1).filter(prime);
const passes=X=>P.every(p=>p>X.length||new Set(X.map(x=>x%p)).size<p);
function rows(X){
  let a=X.slice(1).map((v,i)=>(v-X[i])/2), out=[a];
  while(a.length>1){a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));out.push(a);}
  return out;
}
const groups=new Map();
for(const word of words){
  const X=[0];for(const c of word)X.push(X.at(-1)+2*Number(c));
  const R=rows(X);
  for(let j=1;j+1<X.length;j++){
    const core=X.slice(0,j).concat(X.slice(j+1)), key=core.join(",");
    if(!groups.has(key))groups.set(key,{core,views:[]});
    groups.get(key).views.push([X[j],R]);
  }
}
let total=0;const merge={}, cold={};
for(const {core,views} of groups.values())for(let i=0;i<views.length;i++)
for(let j=i+1;j<views.length;j++){
  const [x,A]=views[i],[y,B]=views[j],both=[...core,x,y].sort((a,b)=>a-b);
  if(Math.abs(x-y)!==4||core.some(z=>Math.min(x,y)<z&&z<Math.max(x,y)))throw Error("shift");
  if(!passes(core)||!passes(both))throw Error("wheel");
  const a=rows(core).at(-1)[0],b=rows(both).at(-1)[0];
  if(a>1||b>1||A.at(-1)[0]!==2||B.at(-1)[0]!==2)throw Error("XOR");
  const d=A.findIndex((row,t)=>row.every((v,k)=>v===B[t][k]));
  merge[d]=(merge[d]??0)+1;cold[[a,b]]=(cold[[a,b]]??0)+1;total++;
}
console.log(total,merge,cold);
```

Coverage through prime 67 is more than enough: both-site cases have at most 48 selected offsets; any larger prime is automatically omitted. The finite counting proof groups by an erased physical site, as suggested by the [local-update/global-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md). Three older methodological checks: [November square-sum recovery](../05-knowledge/results/square_sum_archive_stability_20261102/RECOVERY.md) warns against confusing a repeated transcript with a distinct case; [October adaptive mod-19 memory](../05-knowledge/results/adaptive_mod19_certificate_memory_20261004.md) keeps the named source as a sidecar; [July unit-residue lemma](../01-canon/theorems/THM-593-unit-residue-lemma-tight-slope.md) illustrates why complete forbidden-residue checks cannot be replaced by average density. None supplies a theorem about the occurrence of these prime tuples.


## Genuine-prime regression: all four states in the same wheel and signed chamber

This is a separate **actual-prime** witness at short span, not a realization of any of the longer admissible tapes above. In four genuine windows [x,x+28] the marked prime offsets are fixed at {0,10,18,28}. The hidden offsets 12 and 16 realize all four occupancy states:

| Hidden prime offsets | Start x | All prime offsets | Actual half-gaps | Apex |
|---|---:|---|---|---:|
| Neither | 21,953,130,151 | 0,10,18,28 | 5,4,5 | 0 |
| 12 only | 27,365,557,171 | 0,10,12,18,28 | 5,1,3,5 | 2 |
| 16 only | 3,872,907,991 | 0,10,16,18,28 | 5,3,1,5 | 2 |
| Both | 7,355,096,701 | 0,10,12,16,18,28 | 5,1,2,1,5 | 0 |

No dilation is used. The marked integer triangle is identical, and every actual ordinary gap is at most ten. In the two one-site states the full parity tape is (1,1,1,1), and all subsequent Rule 90 rows agree. Their full integer rows agree only at the apex: the first rows (4,2,2) and (2,2,4) are different. Both and neither are cold, and exactly one hidden prime makes the apex 2. The four terminal comparison depths differ with the number of inserted primes.

All four starts are 2,731,681 mod 9,699,690, the primorial through 19. In fact the gcd of their pairwise differences equals that wheel, so this particular quartet has no larger common translation modulus. Every corresponding offset, marked or otherwise, has identical divisibility data for all primes through 19.

All four phases t={alpha(x+1)}, alpha=(sqrt(5)-1)/2, belong to the same connected depth-three signed carry chamber
`((2+alpha)/8, (1+alpha)/4)`. In the dyadic cell 1/4≤t<1/2 this is the intersection of the three zero-carry conditions from the [doubled-rope observer](./cauchy-fourth-power-sampling-of-dyadic-golden-carry-chambers.md). Exact floor tests, not floating point, certify membership below. The test therefore separates a fixed wheel, a fixed connected phase chamber, and a completely fixed marked difference word from actual adjacency of the marks.

**Minimal-span scope.** Among even-offset shapes with even endpoints, ordinary gaps at most 10 even in the neither state, two optional sites separated by four in a single core gap, and apex tuple (0,2,2,0), span 28 is least for four actual-prime states in one residue class through 19. No minimum number of internal marks is imposed here. The proof needs only the necessary condition that the both-state offsets omit a residue at 2,3,5,7. The bounded shape replay checks all cores with endpoints at each smaller even span, including those with only two or three marks. At span 28 it also gives a unique offset shape. This does not give the earliest prime quartet or handle other move sizes or other target apex tuples.

```python
from functools import reduce
from math import gcd, isqrt, prod

def prime(n):
    return n > 1 and (
        n == 2 or (n % 2 and all(n % d for d in range(3, isqrt(n) + 1, 2)))
    )

def apex(offsets):
    a = [(v-u)//2 for u,v in zip(offsets, offsets[1:])]
    while len(a) > 1:
        a = [abs(v-u) for u,v in zip(a, a[1:])]
    return a[0]

def F(m):
    return (isqrt(5*m*m)-m)//2

core = [0,10,18,28]
modes = [[],[12],[16],[12,16]]
starts = [21953130151,27365557171,3872907991,7355096701]
wheel = prod(p for p in range(2,20) if prime(p))
assert wheel == 9699690
assert reduce(gcd, (x-starts[0] for x in starts[1:])) == wheel
for x, mode, h in zip(starts, modes, [0,2,2,0]):
    offsets = sorted(core+mode)
    assert offsets == [i for i in range(29) if prime(x+i)]
    assert x % wheel == 2731681
    assert all(v-u <= 10 for u,v in zip(offsets,offsets[1:]))
    assert apex(offsets) == h
    a = x+1
    assert F(4*a)-4*F(a) == 1
    assert all(F(2*m-1)-2*F(m) == 0 for m in [a,2*a,4*a])

shapes = []
for span in range(6,29,2):
    for mask in range(1 << (span//2-1)):
        C = [0] + [2*j for j in range(1,span//2) if mask>>(j-1)&1] + [span]
        if any(v-u>10 for u,v in zip(C,C[1:])) or apex(C):
            continue
        for a in range(2,span-4,2):
            if any(a<=v<=a+4 for v in C):
                continue
            both = sorted(C+[a,a+4])
            if any(len({v%p for v in both})==p for p in [2,3,5,7]):
                continue
            if [apex(sorted(C+[a])),apex(sorted(C+[a+4])),apex(both)] == [2,2,0]:
                shapes.append((span,C,a))
assert shapes == [(28,[0,10,18,28],12)]
```

This regression settles that the named adjacency switch can occur on real primes while the fixed observation stays the same. It does not imply recurrence in every chamber or say whether such a mechanism can reach the first column from prime 2.
