# Certified rounding brackets for the wrapped Gaussian-square phase

**Finite exact bounds.** Apply [the general phase functional](https://github.com/eliottcassidy2000/math/blob/f2a657a0af68b0a678cca7c116df0e553849d6cf/research/erdos-1440-huffman-phase-limit-general-functional.md) to the resonant random phase θ+Z²/(2 ln2) (mod 1), where Z is standard normal, as in the [growing-congruence phase model](https://github.com/eliottcassidy2000/math/blob/7a34eed17c0216fea89a886653446a40d479ba3d/research/hardy-gilbreath-growing-count-congruence-phase-lock.md). The following rigorous brackets replace approximate grid-only extrema:

- Minimum redundancy over shifts θ is in [0.01830,0.01890] bits.
- Maximum redundancy over shifts θ is in [0.04266,0.04327] bits.
- At θ=0 the redundancy is in [0.02275,0.02315] bits.

These are bounds for the model's limiting Huffman excess, not estimates of prime frequencies.

Let a=ln2 and ω=2πk. For g(v)=2^v−v, its nonzero Fourier coefficients are a/[iω(a−iω)], and the constant coefficient is 1/a−1/2. Multiplying by the characteristic factor (1−iω/a)^(-1/2) gives the Fourier series of G(x)=E g({x+Z²/(2a)}). The coefficient magnitude is at most a^(3/2)/(2πk)^(5/2). The uniform error after retaining K positive and K negative coefficients is at most (4a^{3/2}/[3(2π)^{5/2}K^{3/2}]), less than 0.000006 for K=128.

The target functional is R(θ)=max_{0≤u≤1} [u−2^u+G(θ+u)]. Both g and u−2^u have Lipschitz constants at most 0.387; the periodic G inherits this constant. Therefore sampling θ and u at a uniform mesh 1/N costs at most 3·0.387/(2N) in the global extrema, or 2·0.387/(2N) with θ fixed. At N=2048 these errors, together with the Fourier tail, are less than 0.000290 and 0.000196 respectively.

The truncated grid was computed using integer interval arithmetic scaled by 10^24, rounding each operation outward. Its bounds, as numerators over 10^24, are:
```
min: 18599107417739678246582 .. 18599107417739678247819
max: 42962463228774897257720 .. 42962463228774897258919
at0: 22944909420376665499648 .. 22944909420376665500866
```
Adding the analytic errors gives the brackets above.

## Integer interval replay (Python 3)

The constants π and ln2 are bounded to 24 decimal places; these base bounds also follow directly from Machin's arctangent formula and the convergent series for log((1+x)/(1−x)) at x=1/3. The trigonometric Taylor remainders at |x|≤π, and exp's remainder at 0≤x≤ln2, are all below 10^(-24) for the degrees used. All arithmetic thereafter is implemented with outward integer rounding.
```python
from math import isqrt
Q=10**24
def F(n): return n*Q,n*Q
def add(x,y): return x[0]+y[0],x[1]+y[1]
def neg(x): return -x[1],-x[0]
def sub(x,y): return add(x,neg(y))
def ceil(a,b): return -((-a)//b)
def mul(x,y):
    v=[a*b for a in x for b in y]
    return min(v)//Q,ceil(max(v),Q)
def div(x,y):
    assert y[0]>0
    return min(a*Q//b for a in x for b in y),max(ceil(a*Q,b) for a in x for b in y)
def sq(x): return mul(x,x)
def root(x):
    lo,hi=isqrt(x[0]*Q),isqrt(x[1]*Q)
    return lo,hi+(hi*hi!=x[1]*Q)
pi=(3141592653589793238462643,3141592653589793238462644)
a=(693147180559945309417232,693147180559945309417233)
N,K=2048,128
def trig(x):
    c,s=F(1),x
    A,B=c,s
    xx=neg(sq(x))
    for j in range(1,21):
        A=div(mul(A,xx),F((2*j-1)*2*j))
        B=div(mul(B,xx),F(2*j*(2*j+1)))
        c,s=add(c,A),add(s,B)
    return add(c,(-1,1)),add(s,(-1,1))
def exp(x):
    t=s=F(1)
    for j in range(1,33):
        t=div(mul(t,x),F(j))
        s=add(s,t)
    return add(s,(-1,1))
tr=[trig(div(mul(pi,F(2*(i if i<=N//2 else i-N))),F(N)))
    for i in range(N)]
co=[]
for k in range(1,K+1):
    w=mul(pi,F(2*k))
    den=add(sq(a),sq(w))
    gr,gi=div(a,den),neg(div(sq(a),mul(w,den)))
    r=root(add(F(1),sq(div(w,a))))
    cr=div(root(div(add(r,F(1)),F(2))),r)
    ci=div(root(div(sub(r,F(1)),F(2))),r)
    co.append((sub(mul(gr,cr),mul(gi,ci)),add(mul(gr,ci),mul(gi,cr))))
G=[]
for i in range(N):
    s=sub(div(F(1),a),div(F(1),F(2)))
    for k,(r,v) in enumerate(co,1):
        c,t=tr[k*i%N]
        s=add(s,mul(F(2),sub(mul(r,c),mul(v,t))))
    G.append(s)
H=[sub(div(F(j),F(N)),exp(mul(a,div(F(j),F(N)))))
   for j in range(N+1)]
R=[]
for i in range(N):
    vals=[add(H[j],G[(i+j)%N]) for j in range(N+1)]
    R.append(tuple(max(v[k] for v in vals) for k in (0,1)))
for f in (min,max):
    print(tuple(f(v[k] for v in R) for k in (0,1)))
print(R[0])
```

This supplies verified brackets, not an assertion that the true extrema occur at exactly one sampled shift. Improving both K and N tightens them deterministically.
