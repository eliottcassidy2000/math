# All eighteen invisible exponent shapes at 263 occur unconditionally

On the shared hard phase P≡1 mod 840, P≡−1 mod 131·263, put X=(P+263)/4=786U, gcd(U,786)=1. Exactly **eighteen** exponent shapes occur with a full row count of three. Here are explicit prime inputs and deterministic certificates for all of them. This is a local classification, not a resolution of Erdős–Straus.

The [complete log-box enumeration](https://github.com/eliottcassidy2000/math/commit/5a6b142861c727423bcfc9231b1414758aecc9f5) leaves 26 formal shapes. [Shannon’s phase filter and fifth-power witness](https://github.com/eliottcassidy2000/math/commit/a2c78304eba3ced5f7a3eb6b5b6f5cfd9712230b) correctly cut these down to 18 arithmetic candidates: U≡5 mod 7 has order six, so gcd(6,e₁,…,eₖ)=1. There is one correction to the affine-family count: **(3,2) has no exponent-one factor**. Thus sixteen, not seventeen, of the allowed shapes have a direct affine Dickson construction using a variable simple factor. The two other shapes are (5) and (3,2); the latter does occur, at P=42569767482565681 with U=31³·21319². No Dickson assumption is needed for *any* of the finite witnesses here.

The sixteen affine-shape witnesses were searched by solving the last factor’s CRT constraints once the other factors were fixed, not by waiting for enough random inputs. For (3,2) we solved the two square-residue conditions for the second factor before testing P. The (5) witness is Shannon’s. The two maximum-divisor rows retain the already certified witnesses. The residue convolution below checks the full row independently of the signed-log analysis.

| Exponents | P | cofactor primes in exponent order |
|---|---:|---|
| (1) | 498672721 | 158611 |
| (5) | 146825599153870334510261754666481 | 541831 |
| (1,1) | 122743429201 | 271, 144061 |
| (2,1) | 734488140961 | 271, 3181 |
| (3,1) | 24111507241547041 | 271, 385331 |
| (3,2) | 42569767482565681 | 31, 21319 |
| (4,1) | 3681641769291869041 | 271, 217111 |
| (5,1) | 2224203210336241 | 19, 285709 |
| (6,1) | 16699440921895201 | 19, 112901 |
| (7,1) | 89282386903722984721 | 43, 104473 |
| (8,1) | 19189319084209378478641 | 43, 522191 |
| (9,1) | 1207167548853694909808881 | 43, 763957 |
| (1,1,1) | 100103789397361 | 271, 199, 590399 |
| (2,1,1) | 2420339886457921 | 797, 2381, 509 |
| (2,2,1) | 62501432949683281 | 67, 109, 372739 |
| (3,1,1) | 3370607699763180241 | 271, 151, 356731 |
| (4,1,1) | 1140014249111142721 | 43, 5119, 20719 |
| (1,1,1,1) | 3593024921690401 | 271, 199, 151, 140339 |

## Deterministic certificate replay

Certificate entries list a Lucas base and the complete factorization of n−1. Each listed prime is certified recursively, with small leaves checked by trial division. The Lucas condition used here is stronger than a probable-prime test: every prime divisor of n sees the listed base with order n−1, so n has no smaller prime divisor.

```python
from functools import lru_cache
from math import gcd, isqrt, prod
rows = [
    [[1],"498672721",["158611"]],
    [[5],"146825599153870334510261754666481",["541831"]],
    [[1,1],"122743429201",["271","144061"]],
    [[2,1],"734488140961",["271","3181"]],
    [[3,1],"24111507241547041",["271","385331"]],
    [[3,2],"42569767482565681",["31","21319"]],
    [[4,1],"3681641769291869041",["271","217111"]],
    [[5,1],"2224203210336241",["19","285709"]],
    [[6,1],"16699440921895201",["19","112901"]],
    [[7,1],"89282386903722984721",["43","104473"]],
    [[8,1],"19189319084209378478641",["43","522191"]],
    [[9,1],"1207167548853694909808881",["43","763957"]],
    [[1,1,1],"100103789397361",["271","199","590399"]],
    [[2,1,1],"2420339886457921",["797","2381","509"]],
    [[2,2,1],"62501432949683281",["67","109","372739"]],
    [[3,1,1],"3370607699763180241",["271","151","356731"]],
    [[4,1,1],"1140014249111142721",["43","5119","20719"]],
    [[1,1,1,1],"3593024921690401",["271","199","151","140339"]],
]
cert = {
    "127001503": ["3",[["2",1],["3",2],["643",1],["10973",1]]],
    "154892011": ["2",[["2",1],["3",1],["5",1],["7",1],["13",1],["56737",1]]],
    "242217841": ["7",[["2",4],["3",1],["5",1],["977",1],["1033",1]]],
    "309427099": ["2",[["2",1],["3",1],["17",2],["178447",1]]],
    "325589021": ["3",[["2",2],["5",1],["79",1],["206069",1]]],
    "498672721": ["11",[["2",4],["3",3],["5",1],["7",1],["13",1],["43",1],["59",1]]],
    "1453307047": ["3",[["2",1],["3",1],["242217841",1]]],
    "3872662613": ["2",[["2",2],["7",1],["13",1],["19",1],["313",1],["1789",1]]],
    "12469754101798303": ["3",[["2",1],["3",1],["17",1],["375481",1],["325589021",1]]],
    "3117438525449575751": ["7",[["2",1],["5",3],["12469754101798303",1]]],
    "146825599153870334510261754666481": ["22",[["2",4],["3",2],["5",1],["7",1],["31",1],["8689",1],["34693",1],["3117438525449575751",1]]],
    "1108790702917": ["2",[["2",2],["3",1],["13",1],["239",1],["1433",1],["20753",1]]],
    "1140014249111142721": ["19",[["2",6],["3",3],["5",1],["7",1],["17",1],["1108790702917",1]]],
    "2706868262053": ["2",[["2",2],["3",7],["309427099",1]]],
    "1207167548853694909808881": ["17",[["2",4],["3",2],["5",1],["7",1],["97",1],["912217",1],["2706868262053",1]]],
    "62501432949683281": ["19",[["2",4],["3",2],["5",1],["7",2],["73",1],["120587",1],["201251",1]]],
    "19189319084209378478641": ["34",[["2",4],["3",1],["5",1],["7",1],["41",1],["257",1],["6998489",1],["154892011",1]]],
    "213870531053": ["2",[["2",2],["421",1],["127001503",1]]],
    "3593024921690401": ["22",[["2",5],["3",1],["5",2],["7",1],["213870531053",1]]],
    "5715994606843": ["2",[["2",1],["3",1],["13",1],["1613",1],["45432103",1]]],
    "3370607699763180241": ["11",[["2",4],["3",4],["5",1],["7",1],["13",1],["5715994606843",1]]],
    "7384802111": ["7",[["2",1],["5",1],["7",1],["307",1],["343639",1]]],
    "89282386903722984721": ["19",[["2",4],["3",2],["5",1],["7",1],["1439",1],["1667",1],["7384802111",1]]],
    "16699440921895201": ["22",[["2",5],["3",1],["5",2],["7",1],["353527",1],["2811707",1]]],
    "2420339886457921": ["11",[["2",6],["3",3],["5",1],["7",1],["31",1],["151",1],["197",1],["43397",1]]],
    "7004923187": ["2",[["2",1],["53",1],["491",1],["134591",1]]],
    "2224203210336241": ["29",[["2",4],["3",4],["5",1],["7",2],["7004923187",1]]],
    "3681641769291869041": ["11",[["2",4],["3",4],["5",1],["7",2],["19",1],["536699",1],["1137067",1]]],
    "100103789397361": ["19",[["2",4],["3",1],["5",1],["7",1],["41",1],["1453307047",1]]],
    "24111507241547041": ["22",[["2",5],["3",1],["5",1],["7",1],["17",1],["109",1],["3872662613",1]]],
    "734488140961": ["17",[["2",5],["3",3],["5",1],["7",1],["79",1],["307451",1]]],
    "122743429201": ["11",[["2",4],["3",2],["5",2],["7",1],["4870771",1]]],
    "42569767482565681": ["11",[["2",4],["3",3],["5",1],["7",2],["609517",1],["659881",1]]],
}

@lru_cache(None)
def verify(n):
    if n < 100000000:
        assert n==2 or (n>2 and n%2==1 and all(n%q for q in range(3,isqrt(n)+1,2)))
        return
    a, raw=cert[str(n)]
    a=int(a)
    fs=[(int(q),e) for q,e in raw]
    assert prod(q**e for q,e in fs)==n-1
    for q,e in fs:
        verify(q)
        assert gcd(pow(a,(n-1)//q,n)-1,n)==1
    assert pow(a,n-1,n)==1

assert len(rows)==len({tuple(e) for e,p,qs in rows})==18
for E, P, Q in rows:
    P=int(P); Q=list(map(int,Q))
    assert len(Q)==len(set(Q))==len(E)
    verify(P)
    for q in Q: verify(q)
    U=prod(q**e for q,e in zip(Q,E))
    X=786*U
    assert gcd(U,786)==1 and 4*X-263==P
    assert (P%840,P%131,P%263)==(1,130,262)
    counts=[0]*263
    counts[1]=1
    for q,e in [(P,1),(2,1),(3,1),(131,1)]+list(zip(Q,E)):
        next_counts=[0]*263
        for r in range(1,263):
            for j in range(2*e+1):
                next_counts[r*pow(q,j,263)%263]+=counts[r]
        counts=next_counts
    assert counts[(-P*X)%263]==6
```

The necessity is exactly the previously published superset enumeration and phase filter; the replay here supplies unconditional sufficiency rather than a new infinite-family argument. In particular the certificate says nothing about infinitely many examples of the nonlinear shapes.

## Exact minimum for the (3,2) shape

The P=42569767482565681 witness is the **least** prime input on the hard phase with shape (3,2) and only three triples, not merely a smaller witness than the independently found [Nemenyi certificate](https://github.com/eliottcassidy2000/math/commit/1765244ea657fa99a83eb5349d465cd505867f39). To check minimality, cap U=q³s² at the witness. Both primes are at least 11 and are not 131 or 263. The signed-box rule leaves 15 log pairs, since for each of 131 possible q-logs the s-log is uniquely determined. Scanning the bounded divisors with these pairs gives only seven candidates even without requiring s prime. All have q=31. The six smaller candidates fail by the indicated divisors:

| s | Integer that fails primality | Proper divisor |
|---:|---:|---:|
| 2909 | 792601812923761 | 281 |
| 4981 | 4981 | 17 |
| 11819 | 11819 | 53 |
| 13429 | 13429 | 13 |
| 17111 | 17111 | 71 |
| 19709 | 36382856865813361 | 139 |

Replay addendum (after the certificate code):

```python
M=131
S={0}|{a*b%M for a in (-1,1) for b in (1,2,46,47,48,49,50)}
log={s*pow(2,j,263)%263:j for j in range(M) for s in (-1,1)}
allowed={}
for a in range(M):
    b=(46-3*a)*66%M
    if all((i*a+j*b)%M not in S or (i,j) in ((-3,-2),(0,0),(3,2))
           for i in range(-3,4) for j in range(-2,3)):
        allowed[a]=b
assert len(allowed)==15
cap=31**3*21319**2
C=[]
q=11
while q**3*121<=cap:
    if gcd(q,210*131*263)==1 and log[q%263] in allowed:
        # It is enough to check primality for q in this small bounded range.
        if all(q%d for d in range(3,isqrt(q)+1,2)):
            for s in range(11,isqrt(cap//q**3)+1,2):
                if s==q or gcd(s,210*131*263)!=1: continue
                if log[s%263]!=allowed[log[q%263]]: continue
                U=q**3*s*s
                if U%35==26 and U%263==22: C.append((q,s))
    q+=2
assert C==[(31,s) for s in (2909,4981,11819,13429,17111,19709,21319)]
```
