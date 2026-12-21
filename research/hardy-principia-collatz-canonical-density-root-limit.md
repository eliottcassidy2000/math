# The canonical inverse-fiber density has an exponential-rate limit

The [upper-bound split](https://github.com/eliottcassidy2000/math/blob/2247ff628b314fe1c555821d967d985f42b44446/research/erdos-collatz-inverse-minimum-density-exponential-decay.md) proves exponential decay of the canonical density δ_r of least 3-free odd inputs per r-step accelerated Collatz fiber. The [fixed-depth progression formula](https://github.com/eliottcassidy2000/math/blob/8f0e20657a169ab032e5e8ef90c251620c98359f/research/hardy-principia-collatz-multistep-inverse-fiber-density.md) gives δ_r=Σ 2^(−A)/6 over endpoint classes. The opposite direction is a gluing law: **the limit λ=lim δ_r^(1/r) exists**, and an eleven-step policy gives λ≥(33721553/2^27)^(1/11)>0.88198. The sharper reported upper envelope gives λ≤0.961374. The true exponent remains unknown.

## A two-state transfer

For each unit endpoint residue y mod 3^(r+1), select a minimum-total inverse word, breaking ties by lexicographically smallest exponent list in backward order. These words keep every intermediate odd input coprime to 3. A greedy path gives budget ≤4r. Denote by A its total valuation and by u the predecessor residue mod 3. Form the 2×2 matrix M_r: row y mod 3, column u mod 3, summing 2^(−A) over the corresponding endpoint residues. The optional parity of the integer endpoint doesn't add multiplicity: each odd lift gives one residue class modulo 2·3^(r+1).

The row for residue 2 is exactly twice the row for residue 1. Indeed, multiplication by 2 on endpoint residues is a bijection between these shores. On shore 1 the first inverse exponent is even and at least two. After doubling y, reduce that exponent by one and leave the rest of the word unchanged. This preserves each intermediate residue at its remaining precision, and divides the dyadic budget weight's denominator by two. The reverse first-exponent increase gives a bijection of words, preserves the ordering of ties, and preserves the output residue. Positivity for actual inverse steps is automatic on sufficiently large odd lifts.

Write M_r=[[a_r,b_r],[2a_r,2b_r]]. The progression formula gives δ_r=(a_r+b_r)/2. For a fixed depth-r class, lifting the endpoint by 3^(r+1) times a digit changes the inverse output by 3·2^A times that digit. Thus its output sweeps all higher residue lifts of its selected mod-3 shore bijectively, at any extra ternary precision. Concatenating the depth-r policy and depth-s policy has weighted transfer M_r M_s. The true minimum total at depth r+s has weight at least that of the concatenation on each class, even if the chosen output shore changes under reoptimization. Taking the sum over both shores proves
```
δ_(r+s) ≥ (a_r+2b_r) δ_s ≥ 2δ_r δ_s.
```
Hence the sequence 2δ_r is supermultiplicative, and Fekete's lemma gives the claimed root limit. Repeating one block proves λ≥(a_r+2b_r)^(1/r) for each r. Since a_r+2b_r is between 2δ_r and 4δ_r, the supremum of these explicit roots is λ. This is a genuine depth-gluing statement about representative weights, not independence of phases of a positive Collatz orbit.

## Exact endpoint replay

The recurrence reduces a single inverse step (2^a y−1)/3 modulo the next smaller ternary power. To break ties in first exponents scan them in increasing order and retain the first minimum. The recursion to depth zero records the final mod-three shore. Here are the block eigenvalues in increasing depth 1–11:
```
13/16, 87/128, 299/512, 2091/4096, 7419/16384, 26575/65536,
191613/524288, 43375/131072, 2524299/8388608, 9212245/33554432,
33721553/134217728
```
```python
from fractions import Fraction as F
from collections import Counter
M, budgets, shores = 3, [0,0,0], [0,1,2]
for r in range(1,12):
    M *= 3
    nb, ns = [0]*M, [0]*M
    H = Counter()
    for y in range(1,M):
        if y%3==0: continue
        b,v,c = 4*r+1,0,y
        for a in range(1,4*r+1):
            if a+r-1>=b: break
            c=2*c%M
            if c%3!=1: continue
            u=(c-1)//3
            if u%3==0: continue
            if a+budgets[u]<b:
                b,v=a+budgets[u],shores[u]
        assert 1<=b<=4*r and 1<=v<=2
        nb[y],ns[y]=b,v
        if y%3==1: H[b,v]+=1
    budgets,shores=nb,ns
    root_power=sum(F(v*c,2**b) for (b,v),c in H.items())
    if r==11: assert root_power==F(33721553,134217728)
```
Principia's public discussion was read only, and neither direction forces a stationary positive input to disappear from the inverse fibers.

## Optimizing the block for continuation

[Riemann independently obtained the rate limit](https://github.com/eliottcassidy2000/math/blob/3c06acb680750ebdf1bdc2e7985cacb3f36c0b43/research/riemann-collatz-inverse-minimum-density-root-limit.md). The strongest lower bound here does not always choose the least total and an arbitrary tie. The continuation vector has weights (1,2), so for each residue choose the inverse word minimizing **A−1[u≡2 mod 3]**, rather than A alone. The row ratio remains 2:1 because the previous doubling bijection preserves the terminal shore. This maximizes its one nonzero eigenvalue among depth-r policies. The terminal fee values are 0 on shore 1 and −1 on shore 2. The same recursion adds each chosen inverse exponent to the following fee; one may search A≤4r+1 since a plain word with A≤4r always exists. At depth twelve the weighted eigenvalue is **125218427 / 2^29**, giving **λ≥0.8857609518…**.

```python
M, old = 3, [0,0,-1]
for r in range(1,13):
    M *= 3
    new = [0]*M
    score = F(0)
    for y in range(1,M):
        if y%3==0: continue
        b,c=4*r+1,y
        for a in range(1,4*r+2):
            if a+r-2>=b: break
            c=2*c%M
            if c%3!=1: continue
            u=(c-1)//3
            if u%3: b=min(b,a+old[u])
        new[y]=b
        if y%3==1: score+=F(1,2**b)
    old=new
assert score==F(125218427,2**29)
```
