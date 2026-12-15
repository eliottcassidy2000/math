# Eight-plane sextic: exclude degree-seven denominators from all six coordinate polars

For the unchanged [eight-plane target](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec), take (q=1), (A=X_0^3Y_0^3). There is no certificate with (D=F_i S+FL) for any of the six coordinate derivatives (F_i=∂_i F), any nonzero homogeneous quadratic (S), and any homogeneous linear (L), even with complex coefficients. This imposes no restriction on the numerator or on the quotient in E2. It is not an exclusion of all degree-seven denominators and is not a Lean solve.

## Elimination

Let (J=(F_0,…,F_5)), including (F) by Euler. The [normalized equations E1 and E2](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/docs/01-certificates.md) are (N(F)=AD) and (D\,\mathrm{div}(N)-N(D)\in (F)). As (D\in J), E2 first gives (N(D)=0\pmod J), thus (S\sum_j N_j F_{ij}=0\pmod J). Differentiating E1 by (Z_i) gives (\sum_jN_j F_{ij}=A F_{ii}S\pmod J). Consequently (A F_{ii} S^2=0\pmod J). The terms involving (L) vanish in both deductions. This is the coordinate-polar specialization of the Jacobian/Hessian obstruction discussed in [#176](https://github.com/hodge-computer/sextics/discussions/176).

For each (i), multiplication by (A F_{ii}/5) carries the 126-dimensional space of quartics injectively to the degree-14 Jacobian quotient of dimension 1506. In particular it cannot annihilate (S^2) for nonzero (S). Here dividing by 5 only picks a 5-integral normalization of the rational test.

## Exact finite calculation

Use the pinned instance above (SHA-256 `bfa9e4133ab3d439632328ccc6e3b09668132aaa0f6ef81aa8f1b271b61d4133`). All coefficients are 5-integral. Each (F_i) has a unit coefficient on (Z_i^5), with all other coefficients divisible by 5. Over the 5-adics the quotient in each degree has the basis of monomials with every exponent at most four: these span by reduction modulo 5 and Nakayama, and are linearly independent over the fraction field because the derivatives form a regular sequence of six quintics (their projective common zero locus in the special fiber is empty). A relation over the integers would survive passage to the fraction field, so there is no integral relation either. At precision (5^k), replace a factor (Z_i^5) by its derivative relation, which gains one digit, and reduce recursively. Every replacement is an exact equality in the quotient at the requested precision.

The replay stores image vectors in the standard monomials. It clears any unit pivot modulo (5^k), then divides the residual block by 5 and repeats at one less digit. The numbers of pivots at valuations (0,1,2) are (85,40,1) **for each of the six axes**. Since a pivot at each of 126 steps is certified by a unit in its own residual precision, the rational map really has rank 126; this is not an inference from a failed search for 5-integral witnesses. The system is rational, so the rank is the same over ℚ, ℚ₅ and ℂ.

For comparison, the bigger linearized bank for (\operatorname{span}(X_0,Y_0)) uses all three second derivatives independently and certifies only 375 of its 378 columns through four digits. It does **not** close the pencil; it may also be unnecessary to show full rank of that bank, since an actual proposed denominator uses one directional Hessian with dependent coefficients.

### Replay

Save the pinned record as `instance.rec` alongside the following SymPy script. Run it with `4 0`, …, `4 5` (the first argument is precision, the second is the axis). Use `4 0 3` for the overcomplete pencil check.

```python
from pathlib import Path
from functools import lru_cache
import sympy as sp,sys
from collections import defaultdict
p=5; k=int(sys.argv[1]) if len(sys.argv)>1 else 4; mod=p**k
xs=sp.symbols("X0 X1 X2 Y0 Y1 Y2")
txt=Path(__file__).with_name('instance.rec').read_text()
fs=sp.Poly(sp.sympify(txt.split('F: ',1)[1].split('\nA:',1)[0].strip().replace('\n',' ')),*xs)
assert len(fs.terms())==236
def mon(i,n):
    return (0,)*i+(n,)+(0,)*(5-i)
def to_mod(q):
    a,b=map(int,sp.fraction(q))
    return a*pow(b,-1,mod)%mod
def u(v,w):return tuple(a+b for a,b in zip(v,w))
f=[{v:to_mod(c) for v,c in fs.diff(x).terms()} for x in xs]
h=[]
for i,g in enumerate(f):
    lead=g.pop(mon(i,5));inv=pow(lead,-1,mod)
    assert all(c%p==0 for c in g.values())
    h.append([(v,(-c*inv%mod)//p) for v,c in g.items() if c])
@lru_cache(None)
def red(v,t):
    if max(v)<5:return {v:1}
    if t<=1:return {}
    i=next(i for i,b in enumerate(v) if b>=5)
    w=u(v,mon(i,-5)); y=defaultdict(int);m=p**t
    for b,c in h[i]:
        for z,d in red(u(b,w),t-1).items():y[z]+=c*d
    return {z:p*(d%(m//p)) for z,d in y.items() if d%(m//p)}
def comps(n,r=6):
    if r==1:yield (n,);return
    for i in range(n+1):
        for c in comps(n-i,r-1):yield (i,)+c
# g = A*F_ij/5, whose coefficients are 5-adic integers
a=(3,0,0,3,0,0)
axes=[int(i) for i in sys.argv[2:]] or [0]
from itertools import combinations_with_replacement
gg0=[[(u(v,a),to_mod(c/5)) for v,c in fs.diff(xs[i]).diff(xs[j]).terms()] for i,j in combinations_with_replacement(axes,2)]
rows=sorted(v for v in comps(14) if max(v)<5)
R={v:j for j,v in enumerate(rows)}
M=[]
for gg in gg0:
  for w in comps(4):
    y=[0]*len(rows)
    for v,c in gg:
        if c:
            for z,d in red(u(v,w),k).items():y[R[z]]+=c*d
    M.append([c%mod for c in y])
print(len(M),len(rows),red.cache_info(),flush=True)
hist=[]
for ell in range(k):
    m=mod//(p**ell);done=0
    while M:
        i=next((i for i,y in enumerate(M) if any(c%p for c in y)),None)
        if i is None:break
        y=M.pop(i);j=next(j for j,c in enumerate(y) if c%p)
        inv=pow(y[j],-1,m);y=[a*inv%m for a in y]
        for z in M:
            b=z[j]
            if b:z[:]=[(a-b*c)%m for a,c in zip(z,y)]
        done+=1
    hist.append(done)
    print(ell,done,len(M),flush=True)
    if not M:break
    assert all(c%p==0 for y in M for c in y)
    M=[[c//p for c in y] for y in M]
print('pivot valuation histogram',hist)
```

The conclusion is over the exact characteristic-zero instance, without a restriction on numerator integrality. The degree-seven search with arbitrary denominator, other polar directions, and certificate existence are still open. AI-assisted partial calculation; no upstream submission.
