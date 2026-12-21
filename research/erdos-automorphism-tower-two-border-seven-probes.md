# Two trace borders give seven probes at rank five

The [single trace border](./erdos-automorphism-tower-bordered-field-probe-ceiling.md) cannot reach rank five, but adding a second border to a smaller field closes this case exactly. The construction is elementary and general: a center of dimension d and a positive bank of dimension m≤d−2 admit d uniform probes. In the rank-seven center only m=6 now remains undecided (seven or eight); the result is about uniform displacement reads, not tower recurrence.

Let K=F_(2^m), let h=2^(m−1), and first take two independent elements β₁,β₂ of K. Choose α₁,α₂ with Tr(αᵢβⱼ)=δᵢⱼ, by nondegeneracy of the trace pairing. On K⊕F₂² define
```
A(v)(a,b₁,b₂) =
  (va + v^h(β₁b₁+β₂b₂), Tr(α₁ v^h a), Tr(α₂ v^h a)).
```
All entries depend linearly on v. For v≠0 the multiplication block is invertible, and eliminating it leaves the identity 2×2 Schur complement: the (i,j) term is Tr(αᵢ βⱼ v^(2h−1))=δᵢⱼ. Now put the seam *between* the two border coordinates, i.e. let J(a,b₁,b₂)=(0,b₂,0). Adding J just replaces the identity Schur complement by a unit upper triangular matrix. Therefore A(v) and A(v)+J are both invertible at all nonzero v, while J itself is rank one and nonzero. Changing the output basis identifies its image with the named z. Each column is an allowed actual displacement probe; the seven columns thus work simultaneously for all 31 nonzero bank vectors and both seam values at m=5.

More generally use a border of width b=d−m when 2≤b≤m, choosing b independent β and trace-dual α. The same calculation leaves I_b or I_b+E₁₂. If fewer bank bits are wanted, restrict the domain of parameters in this construction. For odd d≥5, taking m=d−2, b=2 and restricting reaches every smaller m. The same holds for d=4 and every larger d (the d=3,m=1 case follows by taking I₃ and J=E₁₂ directly). The lower bound d is immediate from spanning the center. This rules out a universal seven-versus-eight gap at rank five, while saying nothing definitive about the one-border case in arbitrary non-field designs.

## Reproducible rank-five coefficients

In K=F₂[t]/(t⁵+t²+1), take β=(1,t), α=(1,t²). Their trace-pairing matrix is the identity. The seam outputs the first border basis vector on the second border input. A direct enumeration of the full seven-bit map gives one zero matrix, one rank-one matrix, and 62 invertible matrices. The following checks all outputs without trusting the Schur-complement argument.

```python
def mul(a,b):
    out=0
    while b:
        if b&1: out^=a
        b>>=1
        a<<=1
        if a&32: a^=37
    return out
def tr(a):
    s=a
    for _ in range(4):
        a=mul(a,a)
        s^=a
    return s
assert [[tr(mul(a,b)) for b in (1,2)] for a in (1,4)]==[[1,0],[0,1]]
for v in range(32):
    f=v
    for _ in range(4): f=mul(f,f)
    for e in (0,1):
        out=set()
        for a in range(32):
            for b in range(4):
                y=mul(v,a)^mul(f,b)
                t=mul(f,a)
                out.add(y | ((tr(t)^(e*(b>>1)))<<5) | (tr(mul(4,t))<<6))
        assert len(out)==(128 if v else 1+e)
```

The clean seven-probe bank also gives the sharp eleven-probe one-error/two-erasure budget by the [shortened Hamming construction](./nemenyi-automorphism-tower-uniform-probes-with-erasures.md).
