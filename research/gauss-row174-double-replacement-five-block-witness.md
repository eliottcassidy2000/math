# Replacing both 7 and 13 leaves a five-block obstruction at row 174

The double replacement `{3,5,11,17,61,809,2003,5897}` does **not** certify the final 8,388,608-half-gap prefix. It admits a tape with a 2 at row 174, column 3,598,628 (zero-based), where the actual cell is zero. The counterfeit tape rejoins the true positions after each of five disjoint blocks and agrees with the actual prime tape outside those blocks. It therefore extends to the actual endpoint; no late pruning can remove it.

The individual 17/7 replacement has a [complete final-prefix proof](./gauss-row174-second-globally-optimal-eight-prime-panel.md). The witness here needs *both* removals: it admits positions divisible by 7 as well as by 13. Thus passing the adjacent-edit witness clauses does not ensure that two harmless-looking switch choices compose. This exact failure is in a different region from the [two seams previously checked](./gauss-row174-four-optimal-panels-two-seams-zero-delay.md).

## Short witness

Prime positions start with p[0]=3. Block starts and ends are half-gap indices, end-exclusive; a block of gaps [a,b) starts at prime position a and finishes at b.
```text
start    end      left prime   replacements
3598667  3598670  60654029     9,3,18
3598670  3598673  60654089     7,29,1
3598673  3598675  60654163     5,75
3598684  3598688  60654509     7,12,6,6
3598698  3598702  60654721     3,18,12,6
```
The 175-gap support of the witness is [3,598,628,3,598,803), with bounding primes 60,653,419 and 60,656,627. Each block uses two nonactual raw gaps, for ten edits in total. On the six original blocks that the decision diagram assigned, only two of 64 selections were nonbinary in this cell: the five displayed blocks, and those five plus [3,598,692,3,598,696). This five-block minimum is within that named decomposition, not among every possible witness.

### Standalone local replay

```py
Q=[3,5,11,17,61,809,2003,5897]
blocks=[
 (3598667,[9,3,18]),(3598670,[7,29,1]),(3598673,[5,75]),
 (3598684,[7,12,6,6]),(3598698,[3,18,12,6])]
P=[]
for n in range(2,7900):
    if all(n%p for p in P if p*p<=n): P.append(n)
def prime(n): return n>1 and all(n%p for p in P if p*p<=n)
L=3598628
positions=[60653419]
while len(positions)<176:
    p=positions[-1]+2
    while not prime(p): p+=2
    positions.append(p)
assert positions[-1]==60656627
actual=[(b-a)//2 for a,b in zip(positions,positions[1:])]
x=actual[:]
for start,opts in blocks:
    i=start-L
    p=positions[i]
    for z in opts:
        u=actual[i]
        lo=u if u<3 else 3+4*((u-3)//4)+(u-3)%2
        hi=u if u<3 else lo+2
        assert z in [lo,hi]
        x[i]=z
        p+=2*z
        assert all(p==q or p%q for q in Q)
        i+=1
    assert p==positions[i]
def apex(a):
    while len(a)>1: a=[abs(b-c) for b,c in zip(a,a[1:])]
    return a[0]
assert (apex(actual),apex(x))==(0,2)
```

I located the branch by starting [Shannon's fixedTail compiler](./shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) at an already-arrived singleton at rank 3,145,728 and descending the first nonconstant row-174 node to a leaf >1. The small replay verifies the obstruction without that search or the entire fixture. The rank and true support are also identified directly in the compiler.
