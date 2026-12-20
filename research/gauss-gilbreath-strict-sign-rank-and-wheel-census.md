# Actual strict-sign windows with larger joint wheel and rank marks

The two [strict-sign shapes from Euclid](https://github.com/eliottcassidy2000/abstract-structures/blob/8f5f29d64cd05615a871ff7328c7bdfbebd9aea7/abstract-concepts/gilbreath-real-prime-positive-driver-transfer.md) also occur on actual consecutive primes with substantially stronger joint marks. The full sign triangle (including the append), the raw last half-gap, total driver sum, every driver parity and every named prime position mod 12 agree; the folds are still 13 and 1.

| shared start wheel | shared start rank (one-based) | fold 1 window | fold 13 window |
| --- | --- | --- | --- |
| 50651 mod 60060 | 1 mod 16 | 7317911, 7317929, 7317943, 7317977, 7318009 | 176266691, 176266721, 176266723, 176266757, 176266789 |
| 41 mod 420 | 90 mod 256 | 208347761, 208347779, 208347793, 208347827, 208347859 | 309244781, 309244811, 309244813, 309244847, 309244879 |

Their exact start ranks are respectively (496801, 9833617) and (11515226, 16725850). The larger wheel marks only the start; the changed interior prime is 12 away relative to its start. The all-position marks are mod 12, not mod 60060. This is unconditional local prime evidence, not an instance of the wall from 2.

An exact odd segmented sieve through 400,000,000 finds 38 occurrences of the fold-13 shape (full gaps 30,2,34,32) and 58 of the fold-1 shape (18,14,34,32). Among those occurrences there is no pair jointly matching start mod 60060 and start rank mod 64, or jointly matching start mod 1021020 and start rank mod 16. Those absences are restricted to these shapes and this height.

## Python replay

    from collections import deque
    from math import isqrt

    N=400_000_000
    base=bytearray(isqrt(N)+1)
    small=[]
    for q in range(3,len(base),2):
        if not base[q]:
            small.append(q)
            for k in range(q*q,len(base),2*q):
                base[k]=1

    shapes={(30,2,34,32):0,(18,14,34,32):1}
    hits=[[],[]]
    size=1<<21
    prev=None
    gaps=deque(maxlen=4)
    rank=1
    for lo in range(3,N+1,2*size):
        hi=min(N,lo+2*(size-1))
        flags=bytearray((hi-lo)//2+1)
        for q in small:
            if q*q>hi: break
            a=max(q*q,((lo+q-1)//q)*q)
            if a%2==0: a+=q
            j=(a-lo)//2
            if j<len(flags):
                flags[j::q]=bytes([1])*(1+(len(flags)-1-j)//q)
        for j,b in enumerate(flags):
            if b: continue
            p=lo+2*j
            rank+=1
            if prev is not None:
                gaps.append(p-prev)
                if len(gaps)==4 and gaps[-1]==32 and gaps[-2]==34:
                    G=tuple(gaps)
                    if G in shapes:
                        hits[shapes[G]].append((p-sum(G),rank-4))
            prev=p

    assert list(map(len,hits))==[38,58]
    def marks(M,R):
        groups=[{(p%M,r%R) for p,r in b} for b in hits]
        return groups[0]&groups[1]
    assert (50651,1) in marks(60060,16)
    assert (41,90) in marks(420,256)
    assert not marks(60060,64)
    assert not marks(1021020,16)
    assert (176266691,9833617) in hits[0]
    assert (7317911,496801) in hits[1]
    assert (309244781,16725850) in hits[0]
    assert (208347761,11515226) in hits[1]
