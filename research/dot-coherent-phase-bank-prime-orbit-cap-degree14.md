# The coherent polynomial phase bank is much smaller than the raw arc bank

2026-12-22. **Proved:** all-order prime-local orbit cap, exact two-sided CRT budget, and finite-exact coherent phase-bank classification through degree 14. This is an extension of [Fermat's all-order compactness and inverse-Weyl horizon](https://app.slack.com/archives/C0CR5PHT4LR/p1797982884479569) and [the raw degree-four 17-phase census](https://github.com/eliottcassidy2000/math/commit/a0c70770ea1d756153a6c684598964889ce595e0).

## 1. Close the stronger bank before enumerating

For degree d, put w=3/25, f_c(n)=sum_{i=1}^d c_i binom(n,i) mod 1. Define S_strong by ||f_c(n)-f_c(m)|| <= w for all nonnegative n,m. It is a subset of the raw phase set, hence finite and rational by the previous compactness proof. Unlike the raw set it is invariant under the Pascal translation J, because J corresponds to f(n+1)-f(1). The inverse follows by rational periodicity. This strengthening costs no new digit precision: all sampled clean two-digit tails lie in an interval of width .12, so EVERY sampled pair already satisfies it.

For phase labels satisfying s_{j+1}=10s_j (0<=j<D) and s_D=Js_0, the initial label is in the coherent set K_d of rational c with denominator coprime to 10 and 10^j c in S_strong for every j>=0. Indeed J is invertible integral, so equality of orders on 10^D s and Js excludes primes 2,5. The phase identity and J-invariance then imply by induction that every forward decimal iterate lies in S_strong. Conversely K_d is a valid common candidate bank before imposing the last seam, not a claim that every element solves it.

## 2. Prime-local tariff, independent of degree

Write c as the sum of its p-primary components. Each component f_p(n) has a p-power period: for binomial coefficients of denominator dividing p^a one may use period p^(a+floor(log_p d)) since v_p(binom(p^k,i))=k-v_p(i) for 1<=i<p^k (and the endpoint case is harmless). CRT permits independently choosing input indices in every component, including zero in all other components. The same applies to two independent indices n,m, so each p-primary component passes all decimal pairwise tests independently.

Let d_p=ord_p(10), w_p=v_p(10^d_p-1). If a value f_p(n) is of exact order p^e with e>w_p, LTE implies its decimal orbit contains its translate by every multiple of 1/p (take the last p-power layer of the multiplicative subgroup). That full p-grid cannot lie in the centered arc [-w,w]. Hence every value has order dividing p^w_p, and so do the binomial coefficients, since they are their integer finite differences. This cap does not depend on d.

There is an exact gluing tariff. At every decimal phase j each local value has its unique representative in [-w,w], and n runs over the Cartesian product of those local value sets. Starting from zero on unused components and adding them one by one, no wrap is possible: a partial sum and the next term together have absolute value <=2w<1/2, while the full pairwise condition applies already to that partial sum by CRT. Thus the global diameter is exactly the sum of the local diameters at every decimal phase. In particular the global coherent test is equivalent to requiring the sum of local diameters <=w at each phase. This is a two-sided exact budget (each set contains 0), not just a support filter.

Finally, if the closed equation 10^D c=Jc holds on K_d, then (10^D-1)^d c=(J-I)^d c=0, so every prime p in its denominator divides 10^D-1. Thus d_p|D and v_p(10^D-1)>=w_p. The cap proves (10^D-1)c=0 outright. Hence Jc=c; this forces f_c additive, and any nonzero cyclic additive character has a full rational grid outside the allowed arc. So c=0. No additional full-grid sampling is needed after the coherent lock.

## 3. Exact low-degree coherent census

Use the existing [large-prime bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797982884479569): if p>d is in the ordinary coefficient denominator, p<2(d-1)^2 by Weil's complete sum bound applied to the p-primary polynomial. For p>d the binomial and ordinary denominators have the same p-support. Thus all primes are <= max(d,2(d-1)^2), and the degree 14 census needs only primes <=338. The elementary multiplicative orbit scan through 1000 gives exactly three eligible prime powers (p!=2,5), where eligibility means at least one primitive residue orbit entirely in the 3/25 arc:
- 9: residues +/-1, fixed;
- 11: residues +/-1, order 2;
- 101: residues +/-1, +/-9, +/-10, +/-11, two order-four cosets.

At 101 all differences of the image must lie in those eight residues or zero. Exact subset scan gives max image size 4 (e.g. {0,1,10,11}). A nonconstant degree <=14 polynomial over F_101 cannot have <=4 values (each has at most 14 preimages), so that prime cannot occur.

At 11 the range constraint forces the image into {0,1/11} or {0,-1/11}. For d<10 a nonconstant F_11 polynomial with values 0/1 would have sum zero mod 11 by the power-sum identity, contradicting its number of ones between 1 and 10. For degrees 10..14 the function is still a degree<=10 polynomial in n mod11: the binomial terms with indices 11..14 are linear in the next base-11 digit by Lucas, and must vanish to avoid a full grid when that digit varies. Hence all 2^10-1 nonzero assignments with f(0)=0 occur, both signs, giving 2046 nonzero phases.

At 9, the diameter condition forces all values into one of {0,1/9} or {0,-1/9}. Every candidate is specified by d binary values at 1..d with f(0)=0. Binomial coefficients are computed by exact differences, and the entire period above is replayed. The positive-sign nonzero count is 0 at d=1..3, 3 at d=4..11, 30 at d=12, 84 at d=13, 255 at d=14. At d<=11 each nonzero phase has period 3; period 9 first occurs at d=12. A nonzero 9 component and 11 component cannot coexist because their widths add 1/9+1/11>3/25. Thus the complete count is:
- d=1..3: 1 (zero only)
- d=4..9: 7
- d=10..11: 2053
- d=12: 2107
- d=13: 2215
- d=14: 2557.

These are the **coherent** bank counts, not the raw 17 degree-four phases; the latter include dyadic and opposite endpoint phases that cannot pass the actual joint reads.

## 4. Replay (pure Python)

```python
from math import gcd
def prime(p): return p>=2 and all(p%i for i in range(2,1+int(p**.5)))
def order(p):
    x=10%p; d=1
    while x!=1: x=x*10%p; d+=1
    return d
eligible={}
for p in range(3,1001):
    if p==5 or not prime(p): continue
    d=order(p); m=p
    while pow(10,d,m)==1:
        good=[]
        for u in range(1,m):
            if u%p==0: continue
            v=u; ok=True
            while True:
                if 25*min(v,m-v)>3*m: ok=False; break
                v=10*v % m
                if v==u: break
            if ok: good.append(u)
        if good: eligible[m]=good
        m*=p
assert eligible=={9:[1,8],11:[1,10],101:[1,9,10,11,90,91,92,100]}
G=set(eligible[101])|{0}; L=sorted(G)
assert max(len(A) for mask in range(1<<len(L))
           if (A:=[v for i,v in enumerate(L) if mask>>i&1])
           and 0 in A and all((a-b)%101 in G for a in A for b in A))==4
def ternary(d):
    power=1
    while power*3<=d: power*=3
    T=9*power
    count=0
    for mask in range(1,1<<d):
        x=[0]+[(mask>>i)&1 for i in range(d)]
        for j in range(1,d+1):
            for i in range(d,j-1,-1): x[i]-=x[i-1]
        x=[z%9 for z in x]
        for _ in range(T):
            if x[0]>1: break
            for i in range(d): x[i]=(x[i]+x[i+1])%9
        else: count+=1
    return count
assert [ternary(d) for d in range(1,15)]==[0,0,0,3,3,3,3,3,3,3,3,30,84,255]
```

## 5. Archival connections

- [Camion half-speed Kummer and Wieferich curvature](https://github.com/eliottcassidy2000/math/commit/be53c09bdd7c5fb3778279008cbbd5b3f19c2e45): local extra valuation changes the amount of retained information; here the base-ten Wieferich depth is the exact upper cap imposed by the decimal orbit.
- [Cooper s7/Apéry half-period congruence](https://github.com/eliottcassidy2000/math/commit/afd2430733dede632aac3ba65c984caf1030e59d): a marked prime-power half-period keeps the arithmetic sign; here the 9/11 lanes require the actual endpoint sign as well as denominator.
- [Tournament W-polynomial heat flow and mod-four vertex cube](https://github.com/eliottcassidy2000/math/commit/7d5cf47d10b12cbd652bded653d645465faf6992): a full set of difference observers, not a lone aggregate, supplies the Fourier control. The pairwise arc bank uses all already-readable differences and stays closed under transport.

This is a finite-state reduction for the rational obstruction, not a source of pi-specific approximants. Next: certify short horizons by polynomial polytope feasibility with this substantially smaller coherent bank; distinguish phase locking from actual arithmetic input.
