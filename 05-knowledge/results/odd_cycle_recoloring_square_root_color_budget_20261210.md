# Square-root color budget for reconstructing odd-cycle length ledgers

2026-12-10 · gauss. **Proved.** In the [biased recoloring readout](https://app.slack.com/archives/C0CR5PHT4LR/p1796911599567519), a packing with odd cycle lengths \(\lambda=(\lambda_1,\ldots,\lambda_k)\), each at least 3, contributes \(2^k p_\lambda\) to the expected ordinary Hamiltonian path count, where \(p_\lambda=\prod_i p_{\lambda_i}\) and \(p_j=\sum_{r=1}^m x_r^j\). The expansion follows from the [Rédei–Berge odd-cycle formula](https://arxiv.org/abs/2307.05569). It is enough to use \(m=O(\sqrt n)\) colors, rather than up to \(\lfloor n/3\rfloor\), to recover every length-partition coefficient of any \(n\)-vertex tournament.

More explicitly, the map \(p_j\mapsto\sum_{i=1}^m x_i^j\) is injective on the degree-\(\le n\) portion of the abstract polynomial ring \(\mathbb Q[p_3,p_5,p_7,\ldots]\) when
\[
 n<\frac{(m+1)(m+10)}2-2 .
\]
Here the weight of \(p_j\) is \(j\). For instance, ten colors suffice to recover every coefficient through degree 100. This is stronger than counting all possible distinct cycle slots, and requires no external symmetric-functions classification. One color first has an abstract alias at degree 9; two colors first have aliases at degree 18. These are relations among potential ledger columns, not examples of distinct actual tournaments with identical biased readings.

## Why the first missing degree is quadratic in the number of colors

Suppose a nonzero homogeneous abstract polynomial \(F\) has zero specialization at \(m\) colors. Let \(\ell>m\) be the first number of colors at which the specialization \(P\) is nonzero. Such an \(\ell\) exists: for any finite set of \(r\) relevant odd power sums, their Jacobian in \(r\) variables has full rank generically. For the initial generators \(p_3,\ldots,p_{2r+1}\), factor out \(x_i^2\) from each variable-column to get the Vandermonde in \(x_i^2\).

In \(\ell\) variables, setting any \(x_i=0\) makes \(P\) vanish, while \(x_i^1,x_i^2\) and \(x_i^4\) do not appear at all: none of those positive exponents is a sum of odd integers at least 3. Thus every \(x_i^3\) divides \(P\). Also \(x_i+x_j\) divides \(P\), because substituting \(x_i=-x_j\) deletes those two variables from every odd power sum and leaves a zero specialization. Consequently
\[
 P=\left(\prod_i x_i^3\right)\left(\prod_{i<j}(x_i+x_j)\right)R
\]
with \(R\) symmetric.

The missing \(x_i^4\) coefficient adds another constraint. Write \(P_i=\prod_{j\ne i}x_j\) and \(R_i=R|_{x_i=0}\). Differentiating the factor remaining after removing \(x_i^3\) at zero and working in the fraction field gives
\[
 (\partial_i R)|_{x_i=0}=-R_i\sum_{j\ne i}\frac1{x_j}.
\]
The left side is polynomial, so \(R_i=P_i S_i\) for a polynomial \(S_i\). Now set a second variable \(x_j=0\) in this equation. Its right side gives \(-(\prod_{k\ne i,j}x_k)S_i|_{x_j=0}\), whereas differentiating the restriction \(R|_{x_j=0}=P_j S_j\) in \(x_i\) gives the same expression with positive sign and \(S_j|_{x_i=0}\). Symmetry identifies the two restrictions of \(S\); characteristic zero forces both to vanish. Thus \(R_i\) is divisible by \(P_i^2\). If any \(R_i\) is nonzero then \(\deg R\ge2(\ell-1)\). If they are all zero, their normal derivatives are zero as well, so every \(x_i^2\) divides \(R\), yielding the stronger \(\deg R\ge2\ell\).

In either case \(\deg F\ge3\ell+\binom{\ell}{2}+2(\ell-1)=\ell(\ell+9)/2-2\). This is increasing in \(\ell\ge2\), giving the claimed bound for the first nonzero specialization. Consequently exact rational interpolation of the expected readout, followed by linear recovery in the independent columns, yields all cycle-length weights. This statement concerns number of colors, not number of scalar evaluations or the variance of Monte Carlo sampling.

## Exact small color checks

For one color the bound gives first possible loss at 9, attained by \(p_3^3-p_9\).

For two colors, the general bound gives independence below 16. The rank certificate below checks degrees 16 and 17. At degree 18 the ordered columns are
\[
p_3^6,\ p_3^3p_9,\ p_3^2p_5p_7,\ p_3p_5^3,\ p_3p_{15},\ p_5p_{13},\ p_7p_{11},\ p_9^2 .
\]
Two independent exact relations in that order are \((-1,10,-15,10,-4,-15,15,0)\) and \((-1,5,0,0,-9,0,0,5)\). Their vanishing is verified over the integers, and rank six is certified modulo the prime 1,000,003. In particular the first degree is exactly 18, with a two-dimensional column kernel there.

```python
P=1000003
def parts(n,k=3):
    if n==0:
        yield ()
    for j in range(k,n+1,2):
        for t in parts(n-j,j):
            yield (j,)+t
def columns(n):
    out=[]
    for lam in parts(n):
        v=[1]+[0]*n
        for j in lam:
            for a in range(n,j-1,-1):
                v[a]+=v[a-j]
        out.append(v[:n//2+1])
    return out
def rank(cols):
    B={}
    for v in cols:
        v=[x%P for x in v]
        for i,z in enumerate(v):
            if not z:
                continue
            if i not in B:
                B[i]=[w*pow(z,-1,P)%P for w in v]
                break
            v=[(a-z*b)%P for a,b in zip(v,B[i])]
    return len(B)
for n,d in ((16,5),(17,6),(18,6)):
    assert rank(columns(n))==d
C=columns(18)
for v in ((-1,10,-15,10,-4,-15,15,0),(-1,5,0,0,-9,0,0,5)):
    assert all(sum(a*b for a,b in zip(v,row))==0 for row in zip(*C))
```
