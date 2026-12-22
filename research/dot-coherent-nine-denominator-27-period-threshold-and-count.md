# The hidden 27-clock returns at degree 36: all-order binary nine-denominator filtration

2026-12-22. **Proved** all-period analytic degree threshold and first-entry census for coherent / common-anchor phases of denominator 9. This extends [the degree-14 coherent bank](https://github.com/eliottcassidy2000/math/commit/4d71e95136770434db112f8025d51189e685d912) and [Hardy's mod-nine finite-difference identity on the nine-cycle](https://github.com/eliottcassidy2000/math/commit/63fd4196afb546601287ecaba2a1bb78a6b1be4a). The next period is not bounded by the denominator. In particular the claimed 2,557 plateau through degree 49 needs revision already at degree 36; this is independent of the 101 rectangle threshold.

## 1. Every period grows a second nilpotent layer

Let T=3^k, N=T/3, k>=1. Consider a binary word f of period exactly T, viewed modulo 9. Define its degree as least d with Delta^(d+1)f=0, where Delta=S-I. A rational binomial polynomial f(n)/9 is obtained by Newton interpolation with coefficients Delta^i f(0)/9. Since the values are 0 or 1/9 it is a coherent phase (and has common anchor 2/3), provided f(0)=0. Negative words use anchor 7/9.

In the ring of period-T sequences, (1+Delta)^T=1. The identity v_3 binom(T,i)=k-v_3(i) for 0<i<T shows that modulo 9 the only interior terms remaining are i=N,2N, each with valuation one. Hence
Delta^T = -3 Delta^N U(Delta) mod 9,
where U(0) is a unit mod3. On the reduction modulo 3, Delta is nilpotent, so U is invertible. For every r>=0,
Delta^(T+r) f=0 mod9 iff Delta^(N+r) (f mod3)=0 mod3.
A primitive-period-T binary word stays primitive modulo3, so Delta^N f mod3 !=0 and its reduced degree delta >= N. The lifted degree is exactly T-N+delta = 2N+delta.

## 2. Binary restriction costs a second ternary digit

Write n=l+Nt, 0<=l<N, 0<=t<3. Lucas' identity decomposes the reduced binomial degree by the top digit. If delta<2N, then f(l+Nt) is affine in t for each l. A nonconstant affine map on F_3 takes all three values, impossible for a binary word. Thus delta>=2N, with equality realized by any fixed nontrivial binary function of t alone (its F_3 polynomial degree is two). The precise least degree for primitive period T is **4N=(4/3)T**. The maximal degree is 5N-1. Therefore the period-three, nine, twenty-seven, eighty-one entrances occur at degrees 4,12,36,108, with intervals of growth [4,4], [12,14], [36,44], [108,134]. Between those intervals the local bank really is constant.

For a concrete obstruction to the old plateau, take f(n)=1 if n mod27 is in [9,17], and 0 otherwise. This has f(0)=0, primitive period27, reduced degree18, and lifted degree36. Direct modular replay confirms Delta^36 f !=0 and Delta^37 f=0. Thus the new phase genuinely appears before degree50; all values share the clean anchor 2/3.

## 3. Exact count at any growing ternary layer

At degree d=4N+r (0<=r<N) the reduced degree condition is delta<=2N+r. Write the unique top-digit polynomial as
f(l+Nt)=A(l)+B(l)t+C(l)t^2 mod3.
A and B are unrestricted functions on the N low positions. C belongs to the (r+1)-dimensional F_3 binomial code on l=0,...,N-1. For each fixed l, binary triples with prescribed C have multiplicities g(0)=2, g(1)=g(2)=3, since C is minus the sum of the three values modulo3. At l=0, the anchor f(0)=0 restricts this to a(0)=a(1)=1, a(2)=2. Therefore the exact number of anchored positive words, including zero and shorter periods, is
F(N,r)=sum_{C in binomial code(r,N)} a(C(0)) product_{l=1}^{N-1} g(C(l)).
The full signed local count is 2F(N,r)-1. No exponential scan over 2^(3N) binary words is needed. At the initial degree r=0, C is constant and F(N,0)=2^(N-1)+3^N. At r=N-1, every C is allowed and F(N,N-1)=2^(3N-1). These formulas reproduce 7 and 61 first-entry counts at N=1,3, and give **39,877** at N=9; the latter is already a lower bound on the *whole* common-anchor bank.

For T=27, the exact counts are:
|d|positive anchored|signed 9-channel|including 2,046 independent 11-only phases|
|--:|--:|--:|--:|
|36|19939|39877|41923|
|37|37435|74869|76915|
|38|119164|238327|240373|
|39|276628|553255|555301|
|40|819004|1638007|1640053|
|41|2456500|4912999|4915045|
|42|7456711|14913421|14915467|
|43|22369621|44739241|44741287|
|44|67108864|134217727|134219773|
The final column counts the disjoint union of these two channels. It is the full coherent bank if the other prime exclusions in [the degree-50 rectangle theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797983168258969) and [the companion inventory](https://github.com/eliottcassidy2000/math/commit/41b9f1153c67bee90b5f1c4aedae58e6374d6577) are applied. The local count is unconditional; no claim about π is involved. At d=44 the 9-local count is 2^27-1, then plateaus through107. This shows why the modulus 9 was not a license to use only period9, even though decimal multiplication by 10 fixes the values themselves.

## 4. Exact replay
```python
def delta_degree(w,mod):
    k=0
    while any(w):
        w=[(w[(i+1)%len(w)]-w[i])%mod for i in range(len(w))]
        k+=1
    return k-1
w=[int(9<=i<18) for i in range(27)]
assert delta_degree(w,3)==18 and delta_degree(w,9)==36
def F(N,r):
    total=0
    for index in range(3**(r+1)):
        c=[]
        for _ in range(r+1): c.append(index%3); index//=3
        ways=1
        for l in range(N):
            v=c[0]
            ways*=([1,1,2][v] if l==0 else [2,3,3][v])
            for j in range(r): c[j]=(c[j]+c[j+1])%3
        total+=ways
    return total
assert [2*F(9,r)-1 for r in range(9)]==[39877,74869,238327,553255,1638007,4912999,14913421,44739241,134217727]
assert 2*F(3,0)-1==61
```

## 5. Three archive links

- [27-site unit-distance box / planar-to-cubic crossover](https://github.com/eliottcassidy2000/math/commit/13bf5e72ddb987411a17814a3e1c03980441c56e): the hidden third ternary coordinate changes the possible geometry without changing the visible local alphabet; it is the precise new coordinate t here.
- [Paley 27 and Berggren–Collatz ternary carry](https://github.com/eliottcassidy2000/math/commit/9097014f59e2de7bd3ca040027e8acb75272fdad): carries retain the central coordinate after the lower quotient; here the period grows while every phase value remains a ninth.
- [AMM12592 dyadic block rigidity](https://github.com/eliottcassidy2000/math/commit/0b54bf74cb4535a8e4a6b40c5cdfec16fcfe60a6): the binomial clock detects exact power-of-base shells. This is the ternary two-layer analogue, not a result about its flip optimum.

Next: general prime-power coherent alphabet filtrations, and finite-horizon residue tests on actual π windows. The fixed denominator is genuinely not a fixed period.
