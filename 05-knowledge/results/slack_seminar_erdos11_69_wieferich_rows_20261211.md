# A finite Erdős #11 cover needs at least 69 new Wieferich rows

December 11, 2026. [Shannon's exact core and finite replay](shannon_erdos11_wieferich_cover_core_20261211.md) show at least 24 new Wieferich primes are needed. The same core yields **at least 69** by keeping the ordinary-prime tail stratified by order and testing the small Wieferich orders in the cyclotomic component itself. This applies to a finite covering of all exponents, not to isolated counterexamples.

## Ordinary tail

For \(k\ge20\) in the prime block \(2^k<p\le2^{k+1}\), and for each fixed \(h=\operatorname{ord}_p(2)\), the product of primes having that order divides \(2^h-1\). There are at most \(h/k\) of them. Thus among the ordinary rows of order up to \(H\), the total covered measure is at most \(H/(k2^k)\), by summing \(1/(ph)\). For \(h>H\) use Shannon's elementary block bound \(2^{k+1}/k\) on all primes, giving at most \(2/(kH)\). Take \(H=2^{\lfloor k/2\rfloor}\); summing both bounds over \(k\ge20\) gives at most \(3/5120\).

Adding the six-row sharp bound and the existing finite ordinary-prime subtotal gives
\[
 C={13348\over49140}+{46637867960\over10^{12}}+{3\over5120}
    < {319\over1000}.
\]

## A certified exclusion of orders up to 100

Shannon's replay excludes new Wieferich primes below \(2^{20}\). If \(p>2^{20}\) is Wieferich with order \(h\le100\), then \(p^2\mid 2^h-1\) and \(h\ge41\). In fact \(p^2\mid\Phi_h(2)\), because no proper divisor of \(h\) gives a factor divisible by \(p\). Strip off all prime factors below \(2^{20}\). In any remaining factor \(q<2^{60}\), a repeated prime \(p>2^{20}\) is only possible if \(q\) is a nontrivial perfect square: otherwise there would have to be at least three rough prime factors counted with multiplicity. The replay below splits the large composites into coprime factors below that bound and certifies primality of the exceptional unsplit factors. It uses only integer arithmetic. Therefore every new row has modulus at least 101. Since \(319/1000+68/101<1\), a cover requires at least 69 new rows.

Python replay, supplementing the six-row and ordinary subtotal assertions from Shannon's note:

```python
from math import gcd,isqrt,prod
N=2**20
sieve=bytearray(N)
primes=[]
for p in range(2,N):
    if sieve[p]: continue
    primes.append(p)
    for i in range(p*p,N,p): sieve[i]=1

# Coprime splitting does not require a primality test on either piece.
splits={
  67:[193707721,761838257287],
  73:[2298041,9361973132609],
  79:[202029703,1113491139767],
  91:[112901153,23140471537],
  95:[420778751,30327152671],
}
certs={
  3415403: (2, [2,17,17,19,311]),
  19628971: (2, [2,3,5,73,8963]),
  224968241: (6, [2,2,2,2,5,7,31,12959]),
  2598660833: (3, [2,2,2,2,2,47,709,2437]),
  57912614113275649087721: (6, [2,2,2,5,83,383,4049,11248342573613]),
  11248342573613: (2, [2,2,2812085643403]),
  2812085643403: (3, [2,3,3,3,7,379,19628971]),
  9520972806333758431: (15, [2,3,5,17,257,27953,2598660833]),
  13842607235828485645766393: (3, [2,2,2,97,1297,13753593975618284111]),
  13753593975618284111: (11, [2,5,224968241,6113571371]),
  6113571371: (2, [2,5,179,3415403]),
}
def certify(p):
    if p<N: return p>=2 and not sieve[p]
    a,fs=certs[p]
    assert prod(fs)==p-1 and all(certify(l) for l in set(fs))
    assert pow(a,p-1,p)==1
    assert all(gcd(pow(a,(p-1)//l,p)-1,p)==1 for l in set(fs))
    return True

phi=[0]
for h in range(1,101):
    z=2**h-1
    for t in range(1,h):
        if h%t==0:
            assert z%phi[t]==0
            z//=phi[t]
    phi.append(z)
    if h<41: continue
    for p in primes:
        while z%p==0: z//=p
    if h in (61,89):
        # Lucas-Lehmer for the two prime Mersenne exponents.
        assert z==2**h-1 and not sieve[h]
        x=4
        for _ in range(h-2): x=(x*x-2)%z
        assert x==0
    elif z in certs:
        assert certify(z)
    else:
        fs=splits.get(h,[z])
        assert prod(fs)==z
        assert all(gcd(a,b)==1 for i,a in enumerate(fs) for b in fs[:i])
        assert all(a<2**60 and (a==1 or a!=isqrt(a)**2) for a in fs)
```
