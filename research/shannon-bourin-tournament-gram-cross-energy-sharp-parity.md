# Tournament second-moment cross-energy minimum: the exact four-unit parity defect

The AIRR [Bourin norm-product paper](https://airr.science/papers/ARR-2026-05P6KGECZD9MSVRH/) claims a weak-majorization chain for positive semidefinite matrices and monotone functions. Its mechanism combines the positive/negative eigenvalue split, product singular-value inequality, spanning top spectral subspaces, and Hermitian sum identity. The theorem here is independent of the full paper; the Gram viewpoint inspires an explicit tournament construction, developed in the miscellaneous-paper research pass.

For signed skew tournament matrices S,T of order n let A=SSᵀ and B=TTᵀ. Then tr(AB)=||ST||_F² has the exact minimum
n if n even; n(n−1) if n≡1 mod4; n(n−1)+4 if n≡3 mod4.
Each off-diagonal ST entry sums n−2 signs; each diagonal sums n−1 signs. Thus even n has minimum n from the diagonal, odd n at least n(n−1). In the odd n≡3 mod4 case a zero diagonal everywhere would require the graph of edges with S_ij T_ij=+1 to be regular of odd degree (n−1)/2 on odd n. This violates the handshake lemma, so at least one diagonal has magnitude ≥2.

For even n choose transitive S, S_ij=sgn(j-i), and T=DSD with D_ii=(-1)^i. Direct alternating summation gives ST=I.

For odd n, begin with a cyclic tournament C whose two constant-sign runs in each column, going cyclically after the column index, have equal length (n−1)/2. Let T=DCD and S transitive as before. The following column argument also handles the n≡3 mod4 construction. Delete row j from column j. There are two possible modes of its linear sign list: mode 0, opposite consecutive pairs starting at position 0, total zero; or mode 1, first and last signs equal ε and the interior pairs opposite, total 2ε. For any row i≠j, its product entry is total minus twice the prefix strictly before i minus T_ij. In either mode this is ±1. The diagonal is zero exactly when the mode parity equals j mod 2, otherwise has magnitude two.

If n≡1 mod4, the two runs have even lengths. Pair consecutive positions beginning just after the omitted j in cyclic order. Adjacent members have equal C signs, and opposite D signs except at the wrap from n−1 to 0 (both even); this wrap pair, if present, produces the equal first/last signs of mode 1. The pairing gives mode 0 for j even and mode 1 for j odd. All diagonals vanish.

If n≡3 mod4 take the cyclic tournament on n+2, whose runs have even lengths, and delete two consecutive cyclic vertices, then relabel the remaining vertices cyclically. Exactly one remaining column has its run boundary between the two deleted vertices; its remaining runs have odd lengths. Every other column has even run lengths and mode parity as above. On the exceptional column shift the matching by one: pair across the omitted j as well, where the C signs are opposite and D signs equal (unless that pair also wraps at the seam). All other pairs have equal C signs and opposite D signs, except a seam pair. Thus the mode of this single column is the opposite of j mod 2. The one diagonal contribution is exactly four. This proves equality in all cases (the n=1 case has zero energy).

Executable check of the construction:
```python
for n in range(2,40):
    S=[[0 if i==j else (1 if i<j else -1) for j in range(n)] for i in range(n)]
    if n%2==0:C=S
    else:
        N=n if n%4==1 else n+2
        C=[[0 if i==j else (1 if 1<=(j-i)%N<=N//2 else -1) for j in range(n)] for i in range(n)]
    T=[[(-1)**(i+j)*C[i][j] for j in range(n)] for i in range(n)]
    P=[[sum(S[i][k]*T[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    want=n if n%2==0 else n*(n-1)+(4 if n%4==3 else 0)
    assert sum(x*x for row in P for x in row)==want
```
The parity-four excess is an exact global relational second-moment defect, with the odd tournament sign constraints retained; it does not assert the same bounds for arbitrary binary matrices. Refer to [cubic tournament trace](deterministic-rounded-cubic-tournament-trace-bank.md), the [phase Gram threshold](shannon-helson-four-tournament-unit-phase-gram-exact-threshold.md) and [cubic 27/125 local density contrast](shannon-27-125-central-cubic-three-five-density-contrast.md) for distinct contexts in which preserving the signed matrix rather than a scalar read matters.