# A genuine prime prefix can hide a skipped-prime failure at every dyadic precision

The [forced second-bit Rule 90 lift](https://github.com/eliottcassidy2000/abstract-structures/blob/ec65c0b05d93cf69903edf3b0dfa7a0c6f45ecb7/abstract-concepts/gilbreath-odd-smaller-rule90-forced-second-bit.md) separates residue propagation from a mixed-parity comparison ledger. The archive's [bounded last-gap folds](https://github.com/eliottcassidy2000/math/blob/41127e2f7ad39a85c018a5267cc8f0ae619d5c44/research/gilbreath_bounded_last_gap_residue_intervals_and_cramer_scale_scan_20261214.md) supply the exact changing-right-diagonal coordinate. Here the ambiguity occurs with all labels prime, an unchanged genuine consecutive prefix, and the entire forced two-bit comparison ledger retained.

Let p₀=2,p₁=3,…,pₙ be the true consecutive primes with n≥2. At each absolute-difference gate mark one bit iff its inputs have mixed parity and the odd input is smaller. Keep the prefix through p_(n−1), and substitute another larger odd prime x for pₙ. Let b₀,…,b_(n−1) be the rightmost diagonal of the *old prefix*, starting with b₀=p_(n−1). The moving rightmost diagonal is z₀=x and z_(j+1)=|z_j−b_j|. Its entry z_n is the new apex.

**Exact tail alias criterion.** Fix any dyadic precision M=2^k, k≥2. There are arbitrarily large primes x≡pₙ mod M preserving the entire true difference triangle modulo M and the entire mixed-parity ledger iff the true last gate has odd input smaller **and** every reversed subtraction in the true right diagonal changes its output by a multiple of M. At a verified wall step with incoming leading value 1 and outgoing leading value 1, this is equivalent to the true other parent being 2 rather than 0. In the aliasing case x can give an arbitrarily large apex; the only arithmetic change is omission of primes between p_(n−1) and the replacement.

**Proof.** Congruence of the inputs alone would not generally imply congruence after absolute values. Here use the signs on the changed diagonal, as follows. For sufficiently large x all comparisons on the changed diagonal subtract b_j from z_j, so z_j=x−Σ_(i<j)b_i. For odd-prime labels this entire moving diagonal is odd at its first entry and even on later entries until the last apex. In the true triangle too, for j<n−1, b_j and z_j have the same parity (both prime labels odd at j=0, both even afterward). Thus no affected gate except the last one changes an odd-smaller mark. For congruence modulo M, an additional condition is needed: a true diagonal that used different subtraction signs might not match the all-subtracting diagonal. Precisely, for each j<n, writing r_j for the true moving input at that gate, one needs
`r_j < b_j  ⇒  2(r_j−b_j) ≡ 0 (mod M).`
A reversal at a gate does not change its output residue iff the signed difference equals its own negative modulo M. By induction this condition is necessary and sufficient for agreement at every location on the moving diagonal. It includes the last gate, where the ledger condition separately forces its signs to agree. Combine the congruence and final sign conditions with Dirichlet's theorem in the reduced class pₙ mod M to obtain arbitrarily large replacement primes. The exact statement is therefore the conjunction of the last odd-smaller condition and the displayed reversal condition at earlier gates.

## What agrees in late genuine data, and what extra marking repairs it

For a nonglobal tail replacement above pₙ, a different sufficient criterion guarantees congruence without requiring all signs or being in the final all-subtracting regime: simulate the two diagonals and check that every sign reversal happens at a self-negative modular difference. It is necessary and sufficient by the same induction. At precision 4 every affected earlier difference is even, including the one at the two initial odd prime inputs, so **all those reversals are invisible**. Thus at precision 4 no further condition is needed. The final odd-smaller mark distinguishes 0 from 2 at a good true wall step, but cannot distinguish 2 from a larger 2 mod 4 with the same orientation. In the genuine prefix through 139,999, there are 6,493 verified true endpoints with other parent 2 and preceding leading value 1. All 6,493 admit arbitrarily large prime-labelled aliases modulo 4 with identical odd-smaller ledgers.

At the genuine depth 13,009 endpoint pₙ=139,999 (preceded by 139,991), take x=153,059. The diagonal driver's total is 153,030. The true last comparison is (1,2), the replacement is (1,30), and the apices are 1 and 29. The entire mod-4 triangle and the mixed ledger agree. This is not a counterexample with consecutive primes. The proof of primality for all used labels in this finite example is elementary by a sieve and trial division.

There are also genuine prefixes with aliases at **every fixed dyadic precision**: (2,3,5,7,11) gives the complete subtraction diagonal 11,4,2,2,1, with the fixed drivers 7,2,0,1. Therefore for every k≥2 any larger prime x≡11 mod 2^k has identically the same full residue triangle, the same mixed ledger, and indeed the same entire comparison trichotomy, while the apex is x−10. The infinite family of replacements follows from Dirichlet's theorem on primes in arithmetic progressions; for each concrete k a finite trial-division witness suffices.

At a late endpoint **full equality information** is different from the binary mixed ledger. If a true moving comparison is a tie, its exact equality with known b_j pins z_j. Inverting the preceding sign-marked affine differences pins x uniquely. So a distinct replacement can never retain the full trichotomy on a diagonal with any tie. In the same 13,010-prime scan, the only rightmost construction diagonals without a tie are endpoints 3,5,11; the latest first tie is at row 60 for endpoint 40,693. This is a finite census, not a claim about all prime prefixes. It identifies a sharp distinction: equalities among even entries are invisible to the mixed ledger but would themselves act as exact integer anchors.

## Replay

```python
from math import isqrt
B=140000
prime=bytearray(b'\x01')*(B+1)
prime[0]=prime[1]=0
for p in range(2,isqrt(B)+1):
    if prime[p]:
        prime[p*p:B+1:p]=b'\x00'*((B-p*p)//p+1)
P=[i for i in range(B+1) if prime[i]]
assert len(P)==13010 and P[-2:]==[139991,139999]
eligible=0; ties=[]; untied=[]; diag=[2]
for n,p in enumerate(P[1:],1):
    old=diag[n-1]; v=p; nxt=[p]; hit=None
    for j,a in enumerate(diag):
        before=v; v=abs(v-a); nxt.append(v)
        if not v and hit is None: hit=j+1
    if n>=2 and old==1 and before==2 and v==1: eligible+=1
    if hit is None: untied.append(p)
    else: ties.append((hit,p))
    if p==139999:
        y=153059
        assert all(y%d for d in range(2,isqrt(y)+1)) and (y-p)%4==0
        u=p
        for j,a in enumerate(diag):
            before=y
            e1=((u^a)&1)!=0 and (u<a if u&1 else a<u)
            e2=((y^a)&1)!=0 and (y<a if y&1 else a<y)
            assert e1==e2
            u,y=abs(u-a),abs(y-a)
            assert (u-y)%4==0
        assert (before,y)==(30,29)
    assert v==1
    diag=nxt
assert eligible==6493 and untied==[3,5,11]
assert max(ties)==(60,40693)
```

The scope is the prime-2 **readout** problem with skipped primes allowed. It does not establish that any ambiguity survives genuine consecutiveness, a prime-gap cap, or an exact equality register.
