# When a sharp square rival can also carry the raw square chord

The raw chord here is x+y, where x is the original seed and y is the named landing; the rival is a separate smaller seed reaching y via a different last edge. The statements distinguish the one-cooling spill 1^m 01 from the second cooling 1^m 00.

## One cooling: every odd run length fails the chord, but m=6 survives

In the [sharp m+8 square-rival family](https://github.com/eliottcassidy2000/math/blob/66bf48a0780aa90f8eb9dd883ca1a17be5eb7138/research/collatz-one-cooling-spill-mod81-and-sharp-square-rival.md), u=27v, x=2^m u−1, y=(3^(m+1)u−1)/4. Set B=2^(m+6) and D=2^(m+2)+3^(m+1). The rival square r² and chord square c² satisfy
```
3r²=Bv−5,       4c²=27Dv−5.
```
Any odd prime p|D with (-5/p)=−1 freezes the chord at a nonsquare, independently of the reverse word or the 27 condition. For every odd m, D≡1 mod 4 and D≡3·2^(m+1) mod 5, so (-5/D)=−1 by quadratic reciprocity, with (5,D)=1. Such a prime always exists. At m=5 it is 857. At even m the Jacobi symbol is +1, which alone neither proves nor excludes a bad factor.

There is a genuine simultaneous positive example at m=6, with infinitely many lifts preserving both square marks. Here D=2443=7·349, B=4096 and
```
(128c)²−2443(9r)²=309325.
```
Both factors of D pass the frozen chord test. Use the exact Pell coefficient pair
```
X+Y√2443 = (4549615751720 + 92047709355√2443)
            · (8874529095917582 + 179549245356531√2443)^68 .
```
Recover c=X/128, r=Y/9 and v=(3r²+5)/4096. The modular replay below certifies that all are positive integers, v≡1 mod 4 and 3∤v. Thus this is the same one-cooling branch, with a smaller square rival of length 14 on the same lift; the exponent representation avoids printing thousands of digits. Advancing by 24576 unit steps preserves this phase, and gives infinitely many examples. No claim is made that the chord at this landing is the first chord on the orbit. For contrast, the m=8 norm has no solutions despite passing the frozen chord test; below is the exact continued-fraction check.

## Second cooling: the first square repair always kills the chord

Now x=2^m u−1, y=(3^m u−1)/4 and put D=2^(m+2)+3^m, so 4(x+y)=Du−5. The [forced O,E](https://github.com/eliottcassidy2000/math/blob/92c53e8f33a6647cce10ebfebfa6343151666d2f/research/collatz-second-cooling-exact-fresh-inverse-length.md) leaves shifted height W=3^(m−1)u. Put X=x+1. An inverse suffix with q odd and b even moves has shifted output at least 2^b(2/3)^qW−(2^b−1), by moving even inverses to the end in the relaxed word. Through total length m+4, two extra even moves or more cannot win: at b=2 and q=m the lower bound is 4X/3−3>X. With no extra E the odd-chain smaller source is 7 mod 8. With one extra E, q≤m−2 is too high; q=m−1 can only win when E is last (otherwise the formal output X−(2/3)^r for r>0 is not an integer), in which case the unshifted source is 14 mod 16. For q=m or m+1, a square source requires exactly one odd move after E: zero gives 14 mod 16, two gives 3 mod 8, and three or more gives 7 mod 8. At that insertion the previous O run must have exhausted the 3-adic valuation of W.

Thus at q=m the only square candidate has v₃(u)=0 and rival square r²=(2^(m+1)u−5)/3. Its integrality forces 2^(m+1)u≡2 mod 3, hence Du−5≡2 mod 3: the raw chord is impossible. At q=m+1, the candidate has u=3v with 3∤v and r²=(2^(m+2)v−5)/3. For m=14 the simultaneous chord and rival require
```
(512c)²−4848505(3r)²=72399895.
```
This generalized Pell equation has no integer solutions, even before imposing divisibility on its coordinates. Hence the m=14 second-cooling raw chord cannot be paired with a square rival through **18 inverse steps**. This does not exclude longer words or other landings.

### Replay

```python
from sympy.ntheory import sqrt_mod
from sympy.solvers.diophantine.diophantine import PQa,length,diop_DN

D=2443
a,b=8874529095917582,179549245356531
X,Y=4549615751720,92047709355
assert a*a-D*b*b==1 and X*X-D*Y*Y==309325
for _ in range(68): X,Y=a*X+D*b*Y,b*X+a*Y
assert X%128==0 and Y%9==0
c,r=X//128,Y//9
v,rem=divmod(3*r*r+5,4096)
assert rem==0 and v>0 and v%4==1 and v%3!=0
x,y=64*27*v-1,(2187*27*v-1)//4
assert x+y==c*c and r*r<x
T=lambda n: (3*n+1)//2 if n%2 else n//2
z,old=x,r*r
for _ in range(8): z=T(z)
for _ in range(13): old=T(old)
assert z==T(old)==y and old%2==0
aa,bb=1,0
for _ in range(24576): aa,bb=(a*aa+D*b*bb)%147456,(b*aa+a*bb)%147456
assert (aa,bb)==(1,0)

# LMM generalized-Pell cycle inspections; no cycle reaches |Q|=1.
for D,N,expected in [(20707,2713525,[]),
                     (20707,108541,[79,80]),
                     (4848505,72399895,[74,74])]:
    got=[]
    for r in sqrt_mod(D,N,all_roots=True):
        z=r if 2*r<=N else r-N
        L=length(z,N,D); got.append(L)
        seq=PQa(z,N,D); next(seq)
        assert all(abs(next(seq)[1])!=1 for _ in range(L-1))
    assert sorted(got)==expected
assert not diop_DN(20707,2713525) and not diop_DN(4848505,72399895)
```

The m=8 norm reduction tests primitive norms N and N/25, the only possible square divisor from the coordinate gcd. The m=14 norm is squarefree (5·14479979), so only its primitive norm matters. Archive pointers: [primitive Gaussian sheets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-pythagorean-orientations-primitive-crt-sheets.md), [shared-root phases](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md), and [first-drop versus first-join](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md).
