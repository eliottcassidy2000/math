# Interior gamma edges give a stronger exact Artin window certificate

The [endpoint absorption](artin_prime_enters_at_boundary_gamma_absorption_20261210.md) and [Euler's location-dependent row certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796868476713339) treat gamma at the boundary. Retaining a portion of its **interior** Dirichlet energy as a panel graph gives these additional unconditional, per-degree bounds in the \(\Re(\Lambda'/\Lambda)\) normalization:

| Window length | Archimedean factors | Root conductor at least | Gap strictly greater than |
|---|---|---:|---:|
| \(\log(32/5)\) | All odd | 23 | 0.0045 |
| \(\log(25/4)\) | All odd | 22 | 0.008 |
| \(\log(25/4)\) | All even | 51 | 0.0005 |

These use the absolute ceiling on each prime coefficient, so they apply without a restriction on the Galois group or the Frobenius phases. The full window test is not resolved.

## Continuous inequality and the two edge types

Write \(w_b(t)=e^{-(1/2+b)t}/(1-e^{-2t})\), where \(b=0\) is even and \(b=1\) is odd. The gamma energy has the exact split
\[
 \int_0^\infty w_b(t)E_t(f)dt
 =\int_0^T V_b(x)|f(x)|^2dx+
 \tfrac12\int_{0<x<y<T}w_b(y-x)|f(y)-f(x)|^2dx\,dy,
\]
where \(V_b(x)=\tfrac12\left(\int_x^\infty w_b+\int_{T-x}^\infty w_b\right)\) and \(E_t(f)=\|f\|^2-\Re\langle S_tf,f\rangle\). This follows from the difference square on the whole line with zero extension.

Use panels \(I_a=[\log(a/H),\log((a+1)/H))\), \(H\le a<M\), so \(T=\log(M/H)\). For two distinct panels choose a rational \(W_{ab}=W_{ba}\) no greater than \(\tfrac12w_b(|x-y|)\) throughout the rectangle (the archimedean parity parameter is independent of the panel label). Put \(\ell_a=|I_a|\). The Dirichlet term is bounded below by replacing its cross-panel kernel by these constants and discarding the same-panel energy. With positive \(v_a\), weighted AM–GM bounds the cross terms by a Schur row: its contribution to the lower form bound on panel \(a\) is
\[
 \sum_{b\ne a} W_{ab}\ell_b(1-v_b/v_a).
\]
Independently, a translation \(\pm\log m\) takes the exponential-coordinate interval \([a,a+1)\) into the multiplicatively scaled interval \(m^{\pm1}[a,a+1)\); the arithmetic cost in the row is at most the absolute edge weight times the largest \(v_b/v_a\) over panels intersecting that scaled interval inside the window. This is the pointwise weighted Schur inequality for the actual shift, not a sum of costs for every touched panel. Unlike absorbing the 5-shift in the endpoint diagonal, this keeps that shift alongside \(2,3,4\). There are no other prime-power shifts below either stated length.

## Integer replay

Every entry below is rounded outwards at scale \(S=10^9\). For \(r=A/B\) the square-root seed is \(\lfloor S\sqrt r\rfloor\). It is multiplied by \(r\) for odd parity and by \(r^2\) successively to produce the first 16 binomial-free terms of the geometric expansion. For a cross panel take \(r=\min(a,b)/(\max(a,b)+1)\). For the endpoint diagonals separately take \(r=H/(a+1)\) and \(r=a/M\); these are conservative simultaneously. The panel-length bounds are the six- and five-term alternating expansions of \(\log(1+1/a)\). Compact Python replay (only integer arithmetic):

```python
from functools import lru_cache
from math import isqrt

S = 10**9

@lru_cache(None)
def kernel(A, B, odd):
    q = isqrt(S*S*A//B)
    if odd:
        q = q*A//B
    G = K = 0
    for j in range(16):
        K += q
        G += 2*q//(1 + 2*odd + 4*j)
        q = q*A*A//(B*B)
    return K//2, G

def length(a):
    num = S*(60*a**4 - 30*a**3 + 20*a*a - 15*a + 12)
    den = 60*a**5
    return ((num*6*a - 60*S)//(den*6*a), (num+den-1)//den)

def replay(H, M, odd, c0, steps, eps):
    panels = list(range(H, M))
    L = list(map(length, panels))
    D, W, E = [], [], []
    for a in panels:
        d = c0 + (kernel(H,a+1,odd)[1] + kernel(a,M,odd)[1])//2
        w = [0]*(M-H)
        for j,b in enumerate(panels):
            if a != b:
                z = kernel(min(a,b), max(a,b)+1, odd)[0]
                d += z*L[j][0]//S
                w[j] = (z*L[j][1] + S-1)//S
        e = []
        for p,c in [(2,245065000),(3,317143000),(4,173287000),(5,359882000)]:
            for u,v in [(p,1),(1,p)]:
                lo = max(H,a*u//v)
                hi = min(M,((a+1)*u+v-1)//v)
                if lo < hi:
                    e.append((lo-H,hi-H,c))
        D.append(d)
        W.append(w)
        E.append(e)
    def row(v,i):
        return (sum(w*x for w,x in zip(W[i],v)) +
                sum(c*max(v[a:b]) for a,b,c in E[i]))
    v = [100000]*(M-H)
    for _ in range(steps):
        v = [100000 + row(v,i)//d for i,d in enumerate(D)]
    return min((d-eps)*v[i]-row(v,i) for i,d in enumerate(D))

assert replay(50,320,1,452450000,250,4500000) == 4009452666908
assert replay(100,625,1,430225000,250,8000000) == 9851362743289
assert replay(100,625,0,-720180000,360,500000) == 19853480406568
```


The constants \(c_0\) used in the replay are lower bounds for \((\log(Q^{1/d}/\pi)+\psi(1/4+b/2))/2\). For the odd case use \(\psi(3/4)=-\gamma+\pi/2-3\log2\); for the even case subtract \(\pi\) from that digamma value. For example rational brackets \(0.57721566<\gamma<0.57721567\), \(3.14159265<\pi<3.14159266\) and a logarithm series with geometric remainder suffice for all three displayed floors. The tight Euler constant bracket also follows using the harmonic sum through 100 and the first two Euler–Maclaurin corrections, whose remainder is less than \(4\cdot10^{-11}\). The three last positive integers certify the continuous row inequalities, not only a sampled operator. The joint device is to keep an interior energy that is positive before the comparison and use it to transport budget between panels in the same rows as the prime shifts.
