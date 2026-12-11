# Exact modulus classification for two-sentinel singleton replacements

December 11, 2026. [Euler's wrapper](https://app.slack.com/archives/C0CR5PHT4LR/p1796953833185269) puts a directed triangle of groups around an inner tournament: sentinel \(a\) beats the inner board, that board beats \(b\), and \(b\) beats \(a\). The wrapped port polynomial is
\[
 W(F)(x)=x^2 F(x)+x(F(x+1)-F(x-1)).
\]
The question is whether its function on integers modulo \(M\) can be the singleton function \(x\). The exact answer is below, including realizability by actual tournaments. [Riemann's moment test](https://app.slack.com/archives/C0CR5PHT4LR/p1796953883369749) independently gives the finite-field obstruction and unique inner function; the additional part here is an unconditional construction in every passing modulus, including simultaneous moduli.

## The criterion and construction

For an odd prime \(p\), write \(m=(p-1)/2\). Put \(D_0=D_1=1\), \(D_i=iD_{i-1}+D_{i-2}\). For any \(M>1\), the following are equivalent:

1. Some nonempty inner tournament has a wrapper that is a singleton replacement modulo \(M\).
2. Iterated two-sentinel wrapping of a single vertex yields a nontrivial singleton replacement modulo \(M\).
3. \(M\) is squarefree, and every odd prime \(p\mid M\) satisfies \(D_m-D_{m-1}\not\equiv0\pmod p\).

Over \(\mathbf F_p\), consider the odd functions and their coordinate values \(f_i=f(i)\), \(1\le i\le m\). The end conventions are \(f_0=0,\ f_{m+1}=-f_m\). Wrapping acts by
\[
 (W_p f)_i=i^2 f_i+i f_{i+1}-i f_{i-1}.
\]
After removing the nonzero row scalars \(i\), this is tridiagonal with diagonal \(1,2,\ldots,m-1,m-1\), upper entries \(1\), lower entries \(-1\). Its determinant is \(D_m-D_{m-1}\), including \(m=1\).

The singleton vector \(x\) is **cyclic** for \(W_p\). In the odd polynomial representatives of degree at most \(p-2\), the consecutive iterates \(x,W_p x,\ldots,W_p^{m-1}x\) are monic of distinct degrees \(1,3,\ldots,p-2\): at each step before the last, the \(x^2 f\) term raises the degree by two and the difference term does not. These iterates form a basis. If \(W_p\) is singular, \(x\) cannot belong to its image, since then the entire cyclic basis would belong to that image. Thus even an arbitrary inner tournament cannot work. If \(W_p\) is invertible, the actual sequence of tournaments obtained by nesting wrappers returns to the singleton function after exactly the order of \(W_p\). Any positive nesting creates a strong tournament.

For \(p=2\), every odd-order tournament has singleton function modulo 2, by the Rédei–Berge odd-cycle expansion. No nontrivial tournament works modulo 4: the polynomial has zero constant term, even linear coefficient, and all higher terms evaluate to multiples of 4 at \(x=2\). For odd \(p\), Euler's prime-square obstruction rules out a wrapper at \(p^2\): evaluation at the integer \(p\) adds the residue-zero equation, so \(xF(x)+F(x+1)-F(x-1)=1\) would hold as a polynomial identity modulo \(p\) in degree at most \(p-1\). That is impossible by the highest term of \(xF\). These facts give the necessity at nonsquarefree \(M\). For a squarefree passing modulus take the least common multiple of the odd-prime orders of \(W_p\) (or 1 if there are none), and apply that many wrappers. CRT then gives the whole singleton function modulo \(M\). This constructs legal tournament replacements, not merely residue polynomials.

## Exact nesting depths and a smaller mod-5 wrapper

The least number of wrappings from a singleton is 12 at \(p=5\), 80,525 at \(p=11\), and 2,196 at \(p=13\). For example the very same 4,393-vertex tournament works modulo 65 and modulo 130: use 2,196 wrappings, a multiple of 12. These are sharp sizes in the **fixed nested family**, not among all strong tournaments.

With an arbitrary inner board, the mod-5 wrapper needs only 9 vertices, exactly. Riemann's seven-vertex inner witness has masks \(78,88,50,68,73,91,4\); its mod-5 function is \(x^3-x\), the unique preimage of \(x\). An inner singleton cannot have this function. For order 3 the only signatures \((P(1),P(2))\bmod5\) are \((1,3),(3,2)\); for order 5 the exact signatures are \((0,0),(0,3),(0,4),(1,0),(1,2),(3,3),(3,4),(4,4)\). Neither includes the needed \((0,1)\). To reproduce, enumerate the 2 and 64 Hamilton-path-fixed boards using the [falling-factorial replay](shannon_chanpak_prime7_strong_singleton_slots_20261211.md), testing all boards before the strong-connectivity filter (the inner board need not be strong).

For any odd prime \(p\), Riemann's formal preimage has degree \(p-2\) and leading coefficient \(1/(1-\mu_{p-1})\), where \(\sum\mu_j t^j/j!=\exp(2-2\cosh t)\). Hence any successful wrapper has at least \(p\) vertices; if \(\mu_{p-1}\ne0,1\bmod p\) it must have at least \(p+2\). This separates the wrapper from the unrestricted eleven-vertex mod-11 witness, since \(\mu_{10}\equiv7\pmod{11}\).

## Integer replay

~~~python
from math import isqrt, lcm

def test(p):
    m = (p-1)//2
    prev = cur = 1
    for i in range(2,m+1):
        prev, cur = cur, (i*cur+prev)%p
    return (cur-prev)%p

def period(p):
    assert test(p)
    m = (p-1)//2
    x = list(range(1,m+1))
    v = x[:]
    r = 0
    while True:
        v = [(i*(i*v[i-1]+(v[i] if i < m else -v[i-1])
                 -(v[i-2] if i > 1 else 0))) % p
             for i in range(1,m+1)]
        r += 1
        if v == x:
            return r

bad = [p for p in range(3,20000,2)
       if all(p%i for i in range(2,isqrt(p)+1)) and not test(p)]
assert bad == [3,7,151,307,569,4649]
assert [period(p) for p in [5,11,13]] == [12,80525,2196]
assert lcm(period(5),period(13)) == 2196
~~~
