# Exact local repair boundaries for the 677-cap and 110-prime fences

[Hadamard's two-for-one patch](https://github.com/eliottcassidy2000/math/blob/b7ea87f1e7f44a1e1748c0c3fe3d2827d72c94be/research/hadamard-gilbreath-row238-rephased-111-prime-fence.md#improved-to-110-from-hardys-cap-677-bank) reduces the [cap-677, 111-paid bank](https://github.com/eliottcassidy2000/math/blob/9bc8fe0d6d99237452bebef049ef8c9f0983a67f/research/hardy-gilbreath-row238-rephased-integer-fence-cap677.md) to 110 paid primes with cap 769. An independent exhaustive replay gives three exact neighborhood statements:

1. Independently agreeing with [Parmenides's replay](https://github.com/eliottcassidy2000/abstract-structures/blob/13078ac446c2c5c08899f7f7b87d30de8464e757/abstract-concepts/gilbreath-row238-hardy-677-two-for-one-cap769.md), this patch is the **unique** delete-two/add-one move from that 111-prime bank, with 61,71,809 fixed and all four old large singleton guards free to move. The deleted rows are 105 mod 619 and 477 mod 653. Before adding a new row the six holes are 558,2062,3600,3742,4408,4438; residue 524 mod 769 takes 2062 and 3600.
2. The resulting 110-prime bank has **no** further move of this same type. After removing any two paid rows at least eight nonsingleton holes remain. The replay includes adding back either removed prime at a different residue.
3. On the lower-cap objective, deleting 677 from the 111-prime bank leaves six holes, 360,558,2062,3600,4408,4422. Even allowing 61,71,809 to change, retuning at most two remaining residues still leaves at least six. This independently extends [Weil's local barrier for the two 683 banks](https://github.com/eliottcassidy2000/math/blob/d9606ca16331379bdbc2e6d12d401828dadedaf5/research/weil-gilbreath-row238-two-retunes-cannot-drop-cap683.md) to the newer 677 bank.

Bind U,Q,base,prime,F,flex from the linked 677 verifier; F is the paid list and flex[:3] the old small guards. For the first two statements, an added prime >2241 can cover at most one even offset in the span of length 4482. It cannot leave just four holes, since the minima before adding a row are 6 and 8. It is therefore enough to enumerate primes through 2241. There are 6,105 and 5,995 deletion pairs respectively. No solver or stochastic search is required to verify the claim.
```python
from collections import Counter
from itertools import combinations
sm=flex[:3]
def local_patch(P):
    A=P+sm
    hits={u:{p for p,r in A if u%p==r} for u in U}
    old={p for p,r in P}
    primes=[p for p in range(3,2242) if prime(p) and p not in base]
    forbid={p:{q%p for q in Q} for p in primes}
    low=len(U); sol=[]
    for p,q in combinations(sorted(old),2):
        drop={p,q}; H=[u for u in U if hits[u]<=drop]
        low=min(low,len(H))
        for w in primes:
            if w in old and w not in drop: continue
            for r,k in Counter(u%w for u in H if u%w not in forbid[w]).items():
                if len(H)-k<=4:
                    sol.append((p,q,w,r,sorted(u for u in H if u%w!=r)))
    return low,sol
assert local_patch(F)==(6,[(619,653,769,524,[558,3742,4408,4438])])
F2=[(p,r) for p,r in F if p not in {619,653}]+[(769,524)]
assert local_patch(F2)==(8,[])
# Run the local replay from Weil's linked note without counting the free singleton rows:
assert replay(U,Q,F+sm,677,2)==6
```
For statement 3 the first-move lemma only requires the first changed row to meet an initial hole. The second may be any remaining row and residue; it need not meet an initial hole. None of these results excludes arbitrary 109-prime or cap-673 banks, and no marked site's primality is asserted.
