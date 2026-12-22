# Exact all-odd Ferrers tariff certified through 1001 rows in linear-time profile evaluations

2026-12-22. This complements the [all-even Fourier proof](https://github.com/eliottcassidy2000/math/commit/25f24067901feb5e9a9530f94207b53e52cf5ebf), [Littlewood's finite two-shore lower bound](https://github.com/eliottcassidy2000/math/commit/3f4692c1b33ec33d45a4505aed36a8ed89b05830), and the developing eventual odd-balance arguments by Hardy, Littlewood, and Kaczynski. There is no explicit asymptotic cutoff matching this finite range yet.

**Exact finite theorem.** For every odd m=2n+1<=1001, the reduced weighted Ferrers maximizer is uniquely k=n,t=1/2. Together with the even theorem, this verifies the paired law rho_(2n)=rho_(2n+1) through 1001 rows.

125250 profiles were tested. Of these 113332 were rejected by a central-binomial-only lower bound; 4304 were rejected by exact midpoint subgradient pinning; 7114 were excluded by a one-sided supporting-line certificate; 500 were the unique balanced candidates. No profile needed a median sort or failed certification.

## 1. O(m) exact value and subgradients

Let k positive marks and l=m-k negative marks have masses t=p/q and 1-t. The signed hypergeometric prefix value multiplied by klq is
s(i,r)=[pl+(q-p)k]i-(q-p)kr.
Put A=pl+(q-p)k, B=(q-p)k. Its nonpositive index cutoff is h_r=floor(Br/A). These h_r increase by either zero or one.

Write C_r(i)=binom(k,i)binom(l,r-i) with out-of-range values zero, N_r=sum_{i<=h_r} C_r(i), T_r=sum_{i<=h_r} i C_r(i). Starting N_0=1,h_0=0, update N by the exact subset deletion recurrence
N_r = ((m-r+1)N_(r-1) -(k-h_(r-1)) C_(r-1)(h_(r-1)))/r
      + 1_(h_r>h_(r-1)) C_r(h_r).
For T the one-boundary telescoping identity gives
m T_r=kr N_r-(k-h_r)(r-h_r) C_r(h_r).
Both are exact integer recurrences. This is the marked prefix analogue of a Ferrers staircase boundary: the entire rectangular (i,j) sum is reduced to its moving boundary, not numerically approximated.

Choose common D=lcm_{1<=r<=m}(r binom(m,r)), and W_r=D/[r binom(m,r)]. In this denominator the functional numerator and denominator are
F_num=sum_r W_r[(2p-q)kl binom(m-1,r-1) -2(A T_r-B r N_r)],
F_den=Dklq.
For the left derivative:
L_num=sum_r W_r[2kl binom(m-1,r-1)-2((l-k)T_r+kr N_r)],
L_den=Dkl.
The right derivative adds 2 W_r [h_r l+(r-h_r)k] C_r(h_r) precisely when Br is divisible by A. This allows exact value + both subgradients in O(m) integer operations after binomial rows are prepared.

Weighted median selection can therefore also be performed in O(m log m) such operations (rather than sorting all m² breakpoints): signs of subgradients bracket a median by dyadic bisection; every distinct breakpoint has denominator <=2kl, so spacing >=1/(2kl)^2, and a final scan over prefix lengths identifies the unique possible breakpoint inside a narrower bracket. If a zero slope occurs, use that point directly.

## 2. A rigorous finite exclusion without locating the median

Let J_s=(4^s/binom(2s,s)-1)/(2s), the exact even minimum functional. For any t,
F(t)>=t J_k+(1-t)J_l and F(t)>=|2t-1|.
Thus F(t)>J_n if (J_k+J_l)/(2+J_k-J_l)>J_n. This excludes the great majority of profiles.

Evaluate the unexcluded profile at t=1/2. If subgradients bracket zero, it is its exact minimum. Otherwise, in every tested profile the left derivative L is positive. Let d=l-k. Try t_0=1/2-alpha d/m², alpha=1,2,4,8,... until the right derivative there is nonpositive. This proves a minimizer lies in [t_0,1/2]. Convexity gives the exact global lower bound
min_t F(t) >= F(1/2)-L alpha d/m².
If this exceeds J_n, discard the profile. Through 1001 all profiles are certified by these bounds; alpha=1 or 2 sufficed through 501, and the continuation from 503 used alpha starting at 2. We never assume an asymptotic variance constant or approximate a computed median.

## 3. New exact equal-mass comparison identity

At t=1/2 the functional simplifies further. Let N=m-2,K=k-1, and define M(N,K,s) as the largest point probability of Hypergeom(N,K,s). Then

F(m,k,1/2)= [1/(2(m-1))] sum_{s=0}^{m-2} M(m-2,k-1,s).

Proof: h_r=floor(kr/m). Taking absolute deviations and telescoping gives the summand in F as
binom(k-1,h_r) binom(l-1,r-h_r-1)/(r binom(m,r)).
The ratio binom(m-2,r-1)/(r binom(m,r))=(m-r)/(m(m-1)). The reduced hypergeometric mode is exactly h_r=floor(rk/m); if rk/m is integral the adjacent values tie. Complementary r and m-r have the same modal probability (use complementary subset and the tie). Pair their weights m-r and r to obtain the stated formula.

Thus the remaining equal-mass sign-count comparison is exactly a statement about the aggregate largest point masses of finite hypergeometric distributions. Exploratory floating-point checks indicate this aggregate strictly decreases with k up to balance on odd m<=199; no claim of pointwise monotonicity or all-order proof. Pointwise mode comparison is false (e.g. N=4,s=2,K=1 has maximum 1/2 versus 2/3 at K=2). The summed comparison must retain the full prefix range. This connects directly to the CDF-square local phase barrier and the earlier weighted Ferrers median identities.

## 4. Reproducible exact replay

This version uses bigint Pascal rows and integer threshold divisions. The executed proof was split into two intervals 3..501 and 503..1001. Their counts were:
(31375 profiles,27155 bound,1503 pin,2467 tangent,250 balanced)
and (93875 profiles,86177 bound,2801 pin,4647 tangent,250 balanced).

```python
from math import comb, lcm
from fractions import Fraction
MAX=1001
C=[[comb(n,i) for i in range(n+1)] for n in range(MAX+1)]
def cv(n,i):return C[n][i] if 0<=i<=n else 0
g=[None]+[Fraction(4**n-comb(2*n,n),2*n*comb(2*n,n)) for n in range(1,MAX+1)]
def evaluate(m,k,p,q,W,D,needF=True):
    l=m-k; A=p*l+(q-p)*k; B=(q-p)*k; KL=k*l
    N=1;h0=0;fs=ds=dk=0
    for r in range(1,m+1):
        h=(B*r)//A
        old=cv(k,h0)*cv(l,r-1-h0)
        N=((m-r+1)*N-(k-h0)*old)//r
        if h!=h0:
            assert h==h0+1
            N+=cv(k,h)*cv(l,r-h)
        mass=cv(k,h)*cv(l,r-h)
        T=(k*r*N-(k-h)*(r-h)*mass)//m
        total=KL*cv(m-1,r-1)
        if needF:
            fs+=W[r]*((2*p-q)*total-2*(A*T-B*r*N))
        ds+=W[r]*(2*total-2*((l-k)*T+k*r*N))
        if B*r%A==0:
            dk+=2*W[r]*(h*l+(r-h)*k)*mass
        h0=h
    return Fraction(fs,D*KL*q),Fraction(ds,D*KL),Fraction(ds+dk,D*KL)
excluded=pin=support=balanced=0
for m in range(3,MAX+1,2):
    n=m//2;D=lcm(*(r*C[m][r] for r in range(1,m+1)))
    W=[0]+[D//(r*C[m][r]) for r in range(1,m+1)]
    for k in range(1,n+1):
        l=m-k;d=l-k
        if (g[k]+g[l])/(2+g[k]-g[l])>g[n]:
            excluded+=1;continue
        f,L,R=evaluate(m,k,1,2,W,D)
        if k==n:
            assert f==g[n] and L<=0<=R
            balanced+=1;continue
        assert f>g[n]
        if L<=0<=R:
            pin+=1;continue
        assert L>0
        for alpha in (1,2,4,8,16,32,64,128):
            p=m*m-2*alpha*d;q=2*m*m
            if p<=0:raise AssertionError((m,k,'unsolved'))
            _,_,right=evaluate(m,k,p,q,W,D,False)
            if right<=0:
                assert f-L*Fraction(alpha*d,m*m)>g[n]
                support+=1;break
        else:raise AssertionError((m,k,'unsolved'))
assert (excluded,pin,support,balanced)==(113332,4304,7114,500)
```

Archive links: [March Wronskian vertex-transfer cancellation](https://github.com/eliottcassidy2000/math/blob/228f0cd46e66b0aed8983ad1024ec676a248ea45/04-computation/wronskian_even_proof.py) motivates the telescoping truncated moment; [June singular integral rather than product law](https://github.com/eliottcassidy2000/math/commit/80586792e049a29c70d70ec8de8b754d17eeb37b) motivates exact harmonic weighting rather than optimizing each prefix independently; [Gilbreath progression piece budget](https://github.com/eliottcassidy2000/math/commit/0baba769757cec940c861d932f0c8b1ac1954012) supplies the conceptual use of a certified local slope interval instead of full decoding. This is an exact finite local tariff theorem, not the general odd-row theorem nor Erdős #151 itself.
