# One wrong switch-site divisibility reply costs exactly 13 adaptive probes

For the fixed 1440-phase witness, the task is to recover the **apex only** from the [single-residue switch-site probes](https://github.com/eliottcassidy2000/math/blob/28ef79501df9e033592ca7367a5edf64eb0ad480/research/gauss-gilbreath-1440-single-divisibility-apex-budget.md). Allow repeated columns and one unannounced wrong binary reply, and do not provide a trusted checksum. Then the exact worst-case adaptive budget is **13**. The fixed budget is [21](https://github.com/eliottcassidy2000/math/blob/cc6dc34dacf15dbd9ab355d56196e96f10aa1774/research/gilbreath-1440-apex-single-residue-erasure-eight-vs-sixteen.md), and if repeated columns are forbidden there is no solution with one lie. The claim here is for switch-site probes; it does not make an assertion about a larger menu of arbitrary offsets.

## Factor the observation state before searching

The 152 marked tapes factor exactly as a Cartesian product of 19 core tapes in phases (13,19,41,43) and three independent binary factors (23,29,31). Under the parity mark from the saved tapes, the output is a core output XOR these three binary bits. These are facts about the named phase tape, not consequences merely of 152=19·8.

Maintain two core subsets C and S: core tapes compatible with no lie and with a lie already used on a core query. Among the pure bits keep u unread and o seen once; the rest have at least two agreeing replies. Before a disagreement in a pure bit this describes every hypothesis: a lie in a pure bit can flip exactly one once-read bit while the core must lie in C. After a pure-bit disagreement the lie is spent there; the contested bit costs one more read, the u unread bits cost one each, and the core is in C with noiseless cost. Consequently neither the identities nor the reported values of the three pure bits need to enter the minimax state. This is the same marked-factor idea as the distinction between local pivots and cross-fiber collisions: a product decomposition is useful only after checking that the answer columns and output actually respect it.

At zero lies left the core is an ordinary support search. The mixed search tries a core query, a fresh pure bit, or a verification of a once-read bit. Re-querying a verified pure bit cannot help in the worst case: the agreeing reply leaves the entire state unchanged. A core answer updates the two core supports by the standard clean/spent rule. A minimax replay rules out depth 12 and constructs a depth-13 tree. The two prunes below are independent of the chosen branch order: future truthful replies still require u plus the noiseless core cost; on a clean state every unread pure bit must be queried twice, and every once-read bit once more, even on a fully truthful continuation.

## Replay

Build F and bank(True) from the linked source using the [152 tapes](https://github.com/eliottcassidy2000/math/blob/70d39243edb0057190548d4aa3845aeb53cedad1/research/gilbreath-1440-witness-152-states-six-phase-reads.md). F entries are (switch word, seven named phases). For the three pure factors select either orientation of the bit; the one below is explicit. The same support recursion gives a decoder by storing the first successful action.

```python
from functools import cache
P=(13,19,23,29,31,41,43)
J=(0,1,5,6)
K={}
full=set()
for w,q in F:
    k=tuple(q[j] for j in J)
    b=(q[2]==16,q[3]==15,q[4]==4)
    v=(w.bit_count()+sum(b))%2
    assert k not in K or K[k]==v
    K[k]=v
    full.add((k,b))
assert len(K)==19 and len(full)==152
K=list(K.items())
C=[]
for p,t in bank(True).values():
    j=P.index(p)
    if j in J:
        C.append(sum(1<<i for i,(k,v) in enumerate(K) if k[J.index(j)]==t%p))
assert len(C)==13
U=(1<<len(K))-1
A=sum(1<<i for i,(k,v) in enumerate(K) if v)
B=U^A
def done(s): return not(s&A and s&B)
@cache
def nl(s):
    if done(s): return 0
    return min(1+max(nl(t),nl(s^t))
               for x in C if 0!=(t:=s&x)!=s)
@cache
def ok(c,s,u,o,d):
    if not c: return d>=u+nl(s)
    if not u and not o and done(c|s): return True
    if d<=0 or d<u+nl(c|s) or d<2*u+o: return False
    if u and ok(c,s,u-1,o+1,d-1): return True
    if o and d-1>=1+u+nl(c) and ok(c,s,u,o-1,d-1): return True
    for x in C:
        c1,c0=c&x,c&~x
        s1,s0=(s&x)|c0,(s&~x)|c1
        if (c1,s1)==(c,s) or (c0,s0)==(c,s): continue
        if ok(c0,s0,u,o,d-1) and ok(c1,s1,u,o,d-1): return True
    return False
assert not ok(U,0,3,0,12) and ok(U,0,3,0,13)
```

With e additional announced erasures, the exact adaptive value in this same repetition model is 13+e: erase the first e queries for the lower bound; for the upper bound simply repeat any erased query. Fixed repetition costs 7(3+e). The successful-tape promise remains; no assertion about prime realization follows.
