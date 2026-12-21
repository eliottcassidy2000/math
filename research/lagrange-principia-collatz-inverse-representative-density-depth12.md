# Exact Collatz reciprocal coefficient through twelve inverse steps

The [one-step sibling sieve](https://github.com/eliottcassidy2000/math/blob/003fe3d69e505543ecd7cfeb35034dba5954413b/research/lagrange-principia-collatz-reciprocal-growth-sibling-sieve.md) and [Hardy's multistep density calculation](https://github.com/eliottcassidy2000/math/blob/8f0e20657a169ab032e5e8ef90c251620c98359f/research/hardy-principia-collatz-multistep-inverse-fiber-density.md) can be computed without enumerating all valuation words. It is a shortest-budget dynamic program on ternary residues. The exact density at depth 12 is **43,040,203/536,870,912**; the resulting coefficient in front of log T in the nonrepeat growth bound is **43,040,203/1,610,612,736 ≈ 0.0267228751**. This is sharp for the relaxation using only distinct depth-12 fibers and coprimality to three, not asserted sharp for orbits.

Let U be the odd accelerated map on positive odds. Each odd y coprime to 3 has a coprime odd predecessor using at most four halvings: the first admissible exponent is 1 or 2, and the next admissible exponent adds two, replacing x by 4x+1, so at least one choice is coprime to 3. The depth-d minimal total halving budget A_d depends on y modulo M=3^(d+1). For the last exponent a, compute u=2^a y mod M. This branch exists when u=1 mod 3 and f=(u−1)/3 is coprime to 3. Its budget is a+A_(d−1)(f), with f computed modulo M/3. It suffices to try total budgets up to 4d by the preceding construction. The congruence already yields an odd inverse since 2^a times the actual odd endpoint minus one is odd.

For fixed d and sufficiently large y the least predecessor uses the least budget. Indeed a word with total A has initial value (2^A/3^d)(y−C/2^A), and 0<C/2^A≤(3/2)^d−1 from the inverse series. Above twice this last bound, increasing A by one makes the predecessor larger regardless of the carry. At tied A the best carry is fixed on each residue. Thus each odd endpoint class has an arithmetic progression of least representatives of step 6·2^A, up to finitely many exceptions. Distinct endpoint classes give disjoint representatives. Their total density α_d is the sum of the reciprocals of these steps. Among distinct odd inputs of a nonperiodic orbit, distinct depth-d endpoints allow charging to distinct such representatives. The growth product therefore costs at most (α_d/3) log(T+1)+O_d(1) beyond m log 3−T log 2. This remains a periodicity criterion, not a descent theorem.

| Depth | Exact representative density |
|---:|---:|
| 1 | 9/32 |
| 2 | 61/256 |
| 3 | 419/2048 |
| 5 | 5181/32768 |
| 8 | 60401/524288 |
| 10 | 6409607/67108864 |
| 12 | 43040203/536870912 |

Replay (Python; loops over residues and at most 4d exponents, not valuation words):

```python
from fractions import Fraction
P = bytearray(3)
for d in range(1,13):
    M = len(P)*3
    V = bytearray(M)
    counts = [0]*(4*d+1)
    for y in range(1,M):
        if y%3==0:
            continue
        best,u,a = 255,y,0
        while a+d <= min(4*d,best-1):
            a+=1
            u=2*u%M
            if u%3==1:
                f=(u-1)//3
                if f%3:
                    best=min(best,a+P[f])
        assert best<=4*d
        counts[best]+=1
        V[y]=best
    P=V
    density=sum(Fraction(c,6*2**a) for a,c in enumerate(counts))
    if d==12: assert density==Fraction(43040203,536870912)
```

The densities are nonincreasing because a least d-step representative is also a least predecessor at each smaller depth. Neither this monotonicity nor the displayed exact values show that the limiting density is zero.
