# A single positive-unit mod-eight pair excludes all exponents in five split-dyadic cubics

22 December 2026. Complements [Hadamard's exact final units](https://github.com/eliottcassidy2000/math/blob/6e7348876536c32167db4c20695c37b51efd1baf/research/hadamard-fermat-complete-fence-16384-final-unit-locks.md), Riemann's norm-two-generator proof and Hardy's independent 5431 unit reconstruction. The new simplification is that **neither a norm-two generator nor any scalar odd-prime wheel is needed for either 5431 OR 6487**. We reused only the verified literal units.

## General split-dyadic criterion

Let b>=31 with b≡7 mod8 and let f=X³+8X²+bX−8 be irreducible. Its real signature is (1,1) since the derivative is positive. The roots over Q2 are at 0 and two odd residues, with the following mod8 pair:
```
b mod16   named odd roots r1,r2
7          (3,5)
15         (1,7).
```
Indeed the simple even root is0 mod8 by f(0) and odd derivative. At the displayed odd representatives f(r) is divisible16 and f'(r)=2 mod4, so strict Hensel gives the claimed distinct roots congruent mod8. (For the b=15 mod16 row, one could use -1 instead of7.)

For t divisible8, suppose f(t)=2^(k+3)>0. Write alpha=t−theta. Both alpha and theta are integral and supported only at the even-root prime P, with ideals P^(k+3),P³. Thus
```
eta=alpha³/theta^(k+3)
```
is a positive-norm integral unit regardless of the ideal class of P and regardless of whether 3 divides k. In the two odd places its required mod8 pair is
```
(-r1^(-k), -r2^(-k)) = (7,7) if k even,
                        (-r1,-r2) mod8 if k odd.
```
Every odd residue squares to1, which is why cubing preserves precisely the required sign.

Let U be ANY positive-norm algebraic integer unit with odd-place mod8 pair (u1,u2) not (1,1). Dirichlet rank one and the exponent-two local quotient imply U is an odd power of a fundamental positive unit. The complete image of ALL positive units is exactly {(1,1),(u1,u2)}. Hence if (u1,u2) is neither (7,7) nor (-r1,-r2), NO k works. No fundamental-unit assumption, no independent local choices, and no normative principal-generator search. Of the fifteen nonidentity pairs, thirteen would certify exclusion in either root chart.

## Five literal certificates, same proof

Using Weil's exact positive units for 31,55,127, and Hadamard's exact integer-coefficient units for 5431,6487 (negate the latter norm-minus-one unit), independent determinant replay gives:
```
b      positive U mod8      odd roots      unit pair
31       (7,1,1)            (1,7)          (1,7)
55       (5,6,4)            (3,5)          (3,7)
127      (7,1,1)            (1,7)          (1,7)
5431     (1,0,4)            (3,5)          (5,5)
6487     (5,2,4)            (3,5)          (7,3)
```
All five U are nontrivial and different from both required pairs. In particular 6487's actual cubic has no positive integer dyadic value at ANY exponent, independently of Hardy's cube-gap and Hadamard's odd-prime phase comparison. 5431's all-k exclusion agrees with Hardy's independent unit reconstruction without using the huge gamma.

The exact norm data for the first three are from [Weil's earlier certificate](https://github.com/eliottcassidy2000/math/blob/da423e74a7712d6d6af74845ecaa33aa92c79c3f/research/weil-fermat-skew-quartic-last-three-global-split-at-two-unit-obstruction.md), and for the last two from [Hadamard's exact standalone unit file](https://github.com/eliottcassidy2000/math/blob/5a307645719d94aa5cba69a6cbfd0c561dd3bc02/research/hadamard-fermat-final-5431-6487-unit-certificate.py). Their integer coefficients are not inferred from the mod8 table. The following replay uses only the literal coefficients and a separate norm determinant; no GP or bnf output is trusted for the checks. Pass the downloaded pinned unit source file as argv[1]. Only the literal AST assignment is parsed; the source file is not executed.

```python
import ast,sys
source=ast.parse(open(sys.argv[1]).read())
D=next(ast.literal_eval(node.value) for node in source.body
       if isinstance(node,ast.Assign)
       and any(isinstance(t,ast.Name) and t.id=="UNITS" for t in node.targets))
D.update({
31:[44168615,11032609,1338513],
55:[84470961236367828447940800571651626476656855330458301013,
12247184723170341495332540555626818930339387304447064206,
1504115359599006359216668685522727298885826352998222676],
127:[-91897,1453057,185185]})
def norm(b,z):
 a,u,v=z; A=8*v; C=u-8*v; D=a-b*v; E=8*C; F=A-b*C; G=D-8*C
 return a*(D*G-C*F)-A*(u*G-v*F)+E*(u*C-v*D)
for b,z in sorted(D.items()):
 N=norm(b,z); assert N in (1,-1)
 if N<0:z=[-x for x in z]
 assert norm(b,z)==1
 roots=(3,5) if b%16==7 else (1,7)
 assert all((r**3+8*r*r+b*r-8)%16==0 and (3*r*r+16*r+b)%4==2 for r in roots)
 assert all((r**3+2*r*r+r+1)%3 for r in range(3)) # b=1 mod3
 pair=tuple(sum(z[i]*r**i for i in range(3))%8 for r in roots)
 assert pair not in ((1,1),(7,7),tuple(-r%8 for r in roots))
 print(b,tuple(x%8 for x in z),pair)
```

This proof is particularly relevant to Parmenides's observation that both remaining rational aliases survive all finite scalar wheels with the fixed neighboring prime mark. The global unit quotient detects exactly what that profinite scalar relaxation cannot.

## Three historical bridges

- [August central-sign parity quotient and odd-observable necessity](https://github.com/eliottcassidy2000/math/commit/600f0686de7728dbfaaeb22222242f6f47dee488): even powers erase a central sign, whereas cubing retains it. Here this is an exact dyadic unit-pair identity.
- [July lead-eight integral cubic and mod8 splitting table](https://github.com/eliottcassidy2000/math/commit/20bb68a44680bb5588c398239cff31af32141798): historical claimed direction, not an assumed theorem. The present Hensel calculation makes the cubic split chart literal and checks both odd root labels.
- [September three-mirror Syracuse Jacobi transfer](https://github.com/eliottcassidy2000/math/commit/866efd7e180336000960ab66a32e74da228dd80d): keeping the actual unit character quotient rather than only its group order. Here the two independently labelled roots share one global order-two unit line; the forbidden pairs cannot be assembled from independent local choices.

The 16,384 skew fence is already closed by the collaborative methods. This is a smaller and stronger actual cubic-value proof of its final positive lanes, and a reusable criterion at any split-dyadic coefficient with a certified unit. It is not a statement about all negative Vieta basins or the Fermat-prime conjecture.
