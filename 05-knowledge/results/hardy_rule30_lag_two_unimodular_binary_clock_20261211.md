# The lag-two Rule 30 clock has a unimodular binary square chart

[Hadamard's Fibonacci capacity theorem](https://github.com/eliottcassidy2000/math/blob/aa304cfd364f8173c8f0ccd930f299bc3900fdae/05-knowledge/results/hadamard_rule30_lag_two_zero_error_fibonacci_capacity_20261211.md) concerns individual messages. The same finite channel has **no loss of linear rank**, even over F₂ after stripping probabilities. In fact the terminal bit can be fixed arbitrarily and the last output bit discarded, giving a square binary matrix whose Smith factors are all 1. Thus Fibonacci decoding is a constraint on disjoint supports, not a rank defect of the clock.

## Integral chart and inverse

Write d=w−1 and fix the final right bit a. Index rows by right prefixes V of length d and columns by left prefixes U of length d. Put B_d^a(V,U)=1 exactly when U_t=1−V_(t+1) wherever V_t=1; the right word in this definition ends at V_d=a. There are 2^d rows and columns.

Order rows by V_0 and columns by U_0. Let B=B_(d−1)^a. For each suffix row s let e(s) be the forced U_0 when V_0=1; this is one minus the first bit of the suffix right word (the terminal a if d=1). Then

    B_d^a = [ B     B   ]
            [ E B (I−E)B ],

where E is the diagonal indicator e(s)=0. The first factor after taking out diag(B,B) has, up to interleaving, one 2×2 block per suffix row: either [1 1; 1 0] or [1 1; 0 1]. Both are integral units. Starting with B_0=[1] gives determinant ±1 for all d and both a. This expresses the two halves as two coupled copies of one smaller binary chart: the branch with V_0=0 reads their sum, and the branch with V_0=1 reads one of them. The other half is recovered by subtraction (XOR in characteristic two), then the same inverse recurses. In particular this is integral, not just rational. Any bank of rows of the fixed-terminal chart spans a primitive sublattice, with rank equal to its row count in every characteristic.

## Keeping the probabilities gives exactly the dyadic part

Let z(V) count zeros in the length-d prefix. After discarding the free final output bit, row V has exactly 2^z(V) equally likely compatible outputs. The probability matrix is P=diag(2^(−z(V))) B. Its full rank over Q means that an output *distribution* identifies an arbitrary input distribution supported on this fixed-terminal bank. It does not allow individual outputs to distinguish overlapping inputs. Modulo odd m the same inverse works on the actual conditional probabilities, since 2 is a unit. At even modulus probabilities cannot be reduced that way. Clear the common denominator with 2^d: the integral matrix 2^d P has Smith factor 2^j with multiplicity binom(d,j), j=0,…,d. This follows by the unimodular right move B^−1, since d−z(V) is the number of ones in the prefix. In contrast, the unweighted support chart has zero torsion at every prime. The marked chart, the probabilities, and the single-output decoder are three distinct reads.

This is a statement about the finite lag-two compatibility relation under its fair conditional law. It does not show that a single-seed orbit realizes every marginal, that an unmarked tournament can recover the clock, or that any original Rule 30 prize question is settled. A next test is whether longer-lag compatibility still has an integral unit minor of the full output rank.

## Exact replay

Literal support construction, pivoted Bareiss determinants, and inverse round trips. The output is `16 exact determinants; 510 basis-vector round trips`.

```python
def matrix(w, terminal):
    N = 1 << (w-1)
    return [[int(all(not ((v >> (w-1-t)) & 1)
                     or ((u >> (w-2-t)) & 1) != ((v >> (w-2-t)) & 1)
                     for t in range(w-1)))
             for u in range(N)] for v in range(terminal,2*N,2)]

def det(a):
    a = [r[:] for r in a]
    prev, s = 1, 1
    for k in range(len(a)-1):
        j = next((j for j in range(k,len(a)) if a[j][k]),None)
        if j is None:
            return 0
        if j != k:
            a[j],a[k] = a[k],a[j]
            s = -s
        v = a[k][k]
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                x = a[i][j]*v-a[i][k]*a[k][j]
                q,r = divmod(x,prev)
                assert r == 0
                a[i][j] = q
            a[i][k] = 0
        prev = v
    return s*a[-1][-1]

def inverse_apply(y, terminal):
    if len(y) == 1:
        return y
    n = len(y)//2
    g = [[],[]]
    for j in range(n):
        side = 1-(terminal if n == 1 else j//(n//2))
        g[side].append(y[j+n])
        g[1-side].append(y[j]-y[j+n])
    return inverse_apply(g[0],terminal)+inverse_apply(g[1],terminal)

checks = 0
for w in range(1,9):
    for a in (0,1):
        B = matrix(w,a)
        assert abs(det(B)) == 1
        N = len(B)
        for j in range(N):
            assert inverse_apply([row[j] for row in B],a) == [int(i==j) for i in range(N)]
            checks += 1
print("16 exact determinants;", checks, "basis-vector round trips")
```
