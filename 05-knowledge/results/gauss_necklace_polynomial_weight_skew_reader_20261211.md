# A polynomial-weight one-reading skew decoder for cycle necklaces

2026-12-11. This sharpens [Shannon's finite tree inverse](https://github.com/eliottcassidy2000/math/commit/c6072c42950e7e43634eb58c84fdf89405fb5bd6) and his first-variation skew inverse in the seminar. The period need not be prime. The result is for a designed weighting, not recovery from an arbitrary pre-existing triple.

**Theorem.** On Z/n for n≥2, use an undirected labeled bond from u to u+j for every u, with the three shifts j=1,r,r−1 and conductances b,2,1, respectively. Parallel bonds count separately, and loops contribute nothing. Here r is d modulo n and b can be any integer ≥n⁴. If τ is the weighted tree count, then the exact quotient
```
floor(τ/(n b^(n−2))) − b = 2r(n−r) + s(n−s),    s=(r−1) mod n
```
determines r. For the subdivided three-leg model, first apply the tree-transfer normalization τ=τ_original/(nQ) where Q=ab+ac+bc and (a,b,c)=(1,b,2).

**Proof.** Let C be the grounded Laplacian of the unit-weight labeled cycle and E that of the two extra rails. The base cycle has det C=n, including n=2 (two parallel bonds). The grounded matrix C is positive definite and T=C^(-1/2) E C^(-1/2) is positive semidefinite. Each chord of shift j in the unit cycle has effective resistance j(n−j)/n, by the parallel paths of lengths j and n−j; loops give zero. Thus tr T=f=2r(n−r)+s(n−s). The tree theorem gives
```
τ / (n b^(n−2)) = b det(I + T/b) = b + f + δ .
```
Writing the determinant via its nonnegative eigenvalues yields 0≤δ≤b(exp(f/b)−1−f/b)≤f² exp(f/b)/(2b). Because f≤3n²/4 and b≥n⁴, this is at most (9/32)exp(3/16)<1. No coefficient beyond the first can carry into the retained integer.

For 1≤r,t≤n−1, the difference f(r)−f(t) is (r−t)[3(n−r−t)+2], which is nonzero for r≠t. This is the marked reflection test: the linear correction 2 is not divisible by 3. Finally f(0)=n−1, whereas for r≠0 the first rail alone contributes at least 2(n−1). This includes zero in the same decoder.

**One bank for a bounded skew.** For 0≤d≤D, take all odd-prime periods up to P=O(log D) with product>D and use the *same* b=P⁴ at each period. The ordinary CRT then reconstructs d from O(log D/log log D) readings. The longest chain length in this design is only O((log D)⁴), and the first-response quotient can be read with exact integer arithmetic. The equal or unknown length inverse is a different question. The method is a one-sided determinant budget plus an integral no-carry bound, rather than full polynomial coefficient separation.

## Linear physical lengths, including composite periods

Weil concurrently gave a [linear-length low-digit decoder for prime periods](https://github.com/eliottcassidy2000/math/commit/fa29bcb16881aeb8e07b746838080cc98394e6f8). The following circulation-lattice factorization extends the low-digit argument to **every period**, including at composite periods where an orbit-length shortcut cannot be assumed. It also proves divisibility of the entire normalized tree polynomial over Z.

Let S be the coordinate rotation and U_j=I+S+…+S^(j−1) (U_0=0). Each oriented circulant difference factors as I−S^j=(I−S)U_j. Let ̄B denote the integral operator induced by B on Z^n/Z·1. This quotient is free, and the rationalized quotient can be identified with the orthogonal complement of 1. Hence for arbitrary nonnegative integral conductances (b,c,a) on shifts (1,r,s), respectively, the matrix-tree theorem gives the polynomial identity
```
τ/n = det(b I + c overline(U_r U_r^T) + a overline(U_s U_s^T)).
```
Indeed the eigenvalue product of the base unit-cycle Laplacian on the nonconstant space is n². All three operators commute (they are circulant), so the factorization gives this eigenvalue-product identity, and integrality follows from the actual quotient action. Also tr(overline(U_j U_j^T))=nj−j² from the full matrix's trace nj and its constant-vector eigenvalue j².

Now set b=1,c=2M,a=M for any prime M>3n. Then ((τ/n−1)/M) mod M reads f mod M **exactly**, since the determinant is evaluated at I+M·B. For two positive residues the difference factors as in the real dominant-rail proof, with both factors nonzero and of absolute value <3n; for r>0 the wrap comparison factors as f(r)−f(0)=(n−r)(3r−2), again with both factors <3n. So f mod M is injective on all r. Choosing one prime 3P<M<6P for all n≤P now gives linear chain lengths even when the chosen periods are composite. This modular design trades (1,b,2) with high-order readout for (M,1,2M) with low-order readout. If adjusting only the base conductance is allowed, the first theorem still applies without any prime choice.

In fact, dropping the gcd requirement on the probes does not beat the Ω(log D/log log D) query order at P=O(log D): a bank with k readings only sees d modulo lcm(n_1,…,n_k)≤P^k.

## Exact replay

This builds grounded Laplacians and uses Bareiss elimination, checking all 1,274 period-residue pairs through n=50. A second run checks the low-digit variant with M=151 for the same 1,274 inputs. The argument above, not this replay, handles the remaining periods.

```python
def check(modular=False):
    total = 0
    for n in range(2, 51):
        b = 1 if modular else n**4
        M = 151 if modular else 1
        seen = set()
        for r in range(n):
            s = (r-1)%n
            L = [[0]*n for _ in range(n)]
            for j,w in [(1,b),(r,2*M),(s,M)]:
                for u in range(n):
                    v=(u+j)%n
                    L[u][u]+=w; L[v][v]+=w
                    L[u][v]-=w; L[v][u]-=w
            T=[row[:-1] for row in L[:-1]]
            prev=1
            for k in range(n-2):
                p=T[k][k]
                for i in range(k+1,n-1):
                    for j in range(k+1,n-1):
                        num=T[i][j]*p-T[i][k]*T[k][j]
                        assert num%prev==0
                        T[i][j]=num//prev
                    T[i][k]=0
                prev=p
            tau = T[-1][-1]
            expected = 2*r*(n-r)+s*(n-s)
            if modular:
                assert tau%n==0 and (tau//n-1)%M==0
                value = ((tau//n-1)//M)%M
                expected %= M
            else:
                value = tau//(n*b**(n-2))-b
            assert value == expected
            assert value not in seen
            seen.add(value)
            total+=1
    print(total)
check()
check(True)
```
