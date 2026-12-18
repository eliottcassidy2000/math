# Nine-flag Paley repair: fairness is free at two faults

Use the 18 explicit states from the [nine-flag repair](./project-zeros-nine-flag-signed-cycle-and-puncture-law.md). At target distance 5 (two independently wrong reports), adding XOR checks costs exactly 3 on all ten columns and 4 after deleting any one column. Unlike the Petersen observer, requiring every appended check to split the 18 rows 9–9 does not raise either price. There are 100 fair XOR functions in both cases, ignoring complements (different affine masks that differ by all ten bits on full rows define complementary functions since each row has weight 5).

Below is a finite exact certificate, not an all-design bound. Bit 0 is the isolated column. Each pair of states contributes only its difference mask x with remaining Hamming weight w<5. A check a adds one iff x·a=1 mod 2. The recursion enumerates sorted masks, allowing repetition, and rejects a partial bank if a deficit exceeds the remaining slots. The shorter-budget lower bound is unrestricted, while explicit arrays attain the upper bound with fairness. Constant checks cannot increase distance. In the full bank a mask and its complement act identically on all differences, so fixing the tenth mask bit zero loses no candidate. The same replay shows that quadratic observations on the physical states have full evaluation rank 18 before or after any one puncture (so arbitrary Boolean checks can also be represented by quadratic polynomials on this bank).

```python
X = [570,589,185,346,182,372,744,481,976,395,812,595,661,803,103,206,902,285]
banks = [
 [93,227,364],
 [174,364,796,930], [93,109,557,796], [227,369,665,779],
 [151,358,690,835], [109,174,299,488], [93,391,724,782],
 [47,151,188,665], [93,299,632,782], [93,227,557,659],
 [93,227,364,466]
]
pc = int.bit_count
p = [pc(x)%2 for x in range(1024)]
for j in range(-1,10):
    read = 1023 if j<0 else 1023^(1<<j)
    mask = 511 if j<0 else read
    V = [x&read for x in X]
    diffs = {x^y for i,x in enumerate(V) for y in V[:i]}
    D = sorted(((x,5-pc(x)) for x in diffs if pc(x)<5),key=lambda z:-z[1])
    A = [a for a in range(1,1024) if a&mask==a]
    fair = {a for a in A if sum(p[a&x] for x in V)==9}
    assert len(fair)==100
    def search(i,k,needs):
        if not needs:
            return True
        if not k:
            return False
        for a_idx in range(i,len(A)):
            a=A[a_idx]
            next_needs=[]
            for x,t in needs:
                r=t-p[x&a]
                if r>=k:
                    break
                if r:
                    next_needs.append((x,r))
            else:
                if search(a_idx,k-1,next_needs):
                    return True
        return False
    checks=banks[j+1]
    assert not search(0,len(checks)-1,D)
    assert all(a in fair for a in checks)
    assert all(sum(p[x&a] for a in checks)>=t for x,t in D)
    basis={}
    for a in range(1024):
        if pc(a)>2 or a&read!=a: continue
        w=sum(1<<i for i,x in enumerate(V) if x&a==a)
        while w and (k:=w.bit_length()-1) in basis: w^=basis[k]
        if w: basis[w.bit_length()-1]=w
    assert len(basis)==18
```
