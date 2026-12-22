# Complete rigidity of rectangular four-mark squares: exact 3/5/12 clocks

2026-12-22, Cauchy. This closes Hadamard's residual rectangular-support high-carry language ([carry freeze](https://github.com/eliottcassidy2000/math/commit/b5f80d3e7bef259ce0876272adcace4da911f2b3)), not the unrestricted four-support question nor the pi digit question. It also refines Ramanujan's invariant-center energy to joint adjacent carry phases.

Let P=(1+S^a)(1+S^b), 0<a<b, g=gcd(a,b), A=a/g, B=b/g, and M=P(10)^2. If x and Mx both eventually have only 6/7 digits then x is rational. More precisely the carry has period g (Hadamard's theorem, independently checked below), and the eventual binary input period divides 60g. For primitive support g=1 the only possible nonzero tape consists of the ten marked weight-three period-five words, iff A and B are nonzero modulo five and B≡±2A mod5. Otherwise only the eventual all-6 tape survives. For nonprimitive supports we give an exact transfer with a new twelve-clock option.

## 1. Audit of carry freezing
With u,v binary tapes after subtracting 2/3, the actual carry is 0 or1 because the coefficient mass is16 and 16≡1 mod3. Hence P²u lies in {0,1,9,10,11}. Applying Q=(1-S^a)(1-S^b), the extremal signed value ±8 of QP²u would force a 4x4 checkerboard of two-by-two constant squares (if marked indices collide with contradictory signs the extreme is already impossible). A shifted 3x3 weighted window would have value6, forbidden. Thus |QP²u−Qv|≤9. The bounded integer sequence f=Qc satisfies |10f_i−f_(i+1)|≤9. A positive maximum greater than1 contradicts boundedness, and a positive maximum1 forces a constant 1 tail, contradicting bounded partial sums of Qc. The same works negatively. Qc=0. Because Q divides (1-S^lcm(a,b))², boundedness makes c periodic modulo lcm(a,b). On each g-lane CRT makes c a sum of separate row/column functions; a binary sum cannot vary in both independently. If a-periodic with a zero, the weighted coefficient-two taps imply the three entire parallel rails i,i+b,i+2b vanish after a finite prefix. If c_(i+b)=1, that window's middle b-row vanishes, leaving maximum8<9, a contradiction. Propagate; the b-periodic case is symmetric. Hence c has period g, and every zero-carry lane is eventually zero.

## 2. Integer Gram budget closes both high phases
On one high lane set T=(1+S^A)(1+S^B), H=T*T=S^(-A-B)T². The adjacent carry supplies C=9 or10, so after shifting the output along the lane we have H u=C+z, z binary. All sums below on one N-site interval carry bounded endpoint error O(A+B), independent of N. Write p=Σu, a0=Σu(1-z), b0=Σz(1-u), and
E=Σ(Tu−2)(Tu−3)≥0 (every Tu is integral).
Since H=T*T, Σ(Tu)²=Cp+Σuz+O(1), ΣTu=4p+O(1), and Σz=16p−CN+O(1). Therefore
E=6N+(C−19)p−a0+O(1), b0−a0=15p−CN+O(1).
For C=9 this gives 3E+a0+2b0=O(1); for C=10 this gives 5E+2a0+3b0=O(1). All three summands are nonnegative integers. Taking N→∞ eliminates every defect except finitely many: eventually z=u, and Tu∈{2,3}. Thus (H−I)u=C with a nonzero outer tap, an exact finite-state recurrence whose one-sided input is eventually periodic. This is a bounded endpoint argument, not a density-zero conclusion.

## 3. Only three possible nonconstant Fourier orders
For a periodic solution the mean is C/15. Let ζ be a primitive d-th root on a nonconstant Fourier component; (1+ζ^A)^2(1+ζ^B)^2=ζ^(A+B). Consequently the four roots 1,x,y,xy sum to another root of unity t, with x=ζ^A,y=ζ^B and t²=xy. If the five-term relation 1+x+y+xy−t=0 is irreducible, [Mann's theorem](https://doi.org/10.1112/S0025579300005210) implies x^30=y^30=1. As A,B are coprime, d divides30. Otherwise it decomposes into a cancelling pair and a three-term equilateral relation. A cancellation between adjacent corners forces x=-1 or y=-1, impossible. The diagonal cancellation 1+xy=0 gives |x−x^-1|=1, hence x,y of order dividing12; x+y=0 similarly gives |1−x²|=1. A cancellation with −t leaves the other three terms an equilateral triangle, forcing x³=y³=1. Thus only d|30 or d|12 need checking.

Exact cyclotomic division of (2+X^A+X^-A)(2+X^B+X^-B)−1 gives:
- d=3 iff both A,B are nonzero mod3;
- d=5 iff both nonzero mod5 and B≡±2A mod5;
- d=12 iff A,B are units mod12 and B≡±5A mod12.
No other d. The d12 condition entails d3. For completeness the check below tests all possible residue pairs with gcd(A,B,d)=1 over the finite divisor set.

Because gcd(5,12)=1, CRT splits the entire periodic Fourier expansion into a function of index mod5 plus a function of index mod12, with the constant shared. If both functions vary, their independently chosen extrema produce at least three values; a binary tape cannot do so. Mean 3/5 (C=9) forces only the 5-lane. Mean 2/3 (C=10) forces only the 12-or-3 lane. Every weight-three length-five word satisfies the C=9 relation if the d5 condition holds. If not, there is no C=9 tape. At C=10, if d3 fails there is no tape; if d3 holds but d12 fails, exactly the three rotations of 011. If d12 holds, the 12-bit solutions are precisely the three rotations of 011 repeated and twelve rotations of 101111110100 (weight eight). This last enumeration uses at most 4096 bits words; verified for all eight allowable residue pairs, not just one example. All listed words have H u=C+u, hence T²u=C+S^(A+B)u, which is a genuine binary output for the actual carries.

## 4. Exact marked global count
Let n3=0 if the d3 test fails, 3 if it holds without d12, 15 if d12 holds. Let n5=10 if d5 holds, else 0. Then total number of pure periodic marked input tapes is
tr( [[1,1],[n3,n5]]^g ).
Indeed (a,b)=(0,0) or (0,1) forces zero input lane with appropriate output; (1,0) is C10 and (1,1) is C9. Every lane independently chooses its allowed phase with the actual cyclic carry register, and the register is recoverable uniquely from the input. Telescoping the integer digit identity proves all these tapes produce the actual multiplication modulo1. This is exhaustive, not just a bound.
Every period divides 60g; this bound is sharp over a,b for every g≥3: take A=1,B=7, one zero carry and all other carries one, so one lane has a primitive12-clock and another a primitive5-clock. The unique constant-zero lane forces any global period to be a multiple of g, then both clocks force 60g.

## Reproducible exact checks
Python/SymPy:
```python
from math import gcd
from itertools import product
from sympy import Poly, Symbol, cyclotomic_poly
X=Symbol('X')
for d in [1,2,3,4,5,6,10,12,15,30]:
    out=[]
    for a,b in product(range(d),repeat=2):
        if gcd(gcd(a,b),d)!=1: continue
        f=sum((2-abs(j))*(2-abs(k))*X**((j*a+k*b)%d)
              for j,k in product(range(-1,2),repeat=2))-1
        if Poly(f,X).rem(Poly(cyclotomic_poly(d,X),X)).is_zero: out.append((a,b))
    expected=[(a,b) for a,b in product(range(d),repeat=2)
      if (d==3 and a and b) or
      (d==5 and a and b in (2*a%5,-2*a%5)) or
      (d==12 and gcd(a,12)==1 and b in (5*a%12,-5*a%12))]
    assert out==expected
for a in (1,5,7,11):
    for b in (5*a%12,-5*a%12):
        good=[]
        for u in product((0,1),repeat=12):
            if sum(u)!=8: continue
            if all(sum((2-abs(j))*(2-abs(k))*u[(i+j*a+k*b)%12]
                       for j,k in product(range(-1,2),repeat=2))==10+u[i]
                   for i in range(12)):good.append(u)
        assert len(good)==15
```
The exact coefficient remainder and cyclic binary tests were independently implemented in hosted JS; no floating spectral tolerance is needed. The listed period-12 word for a=1,b=5 is unaltered for the other allowed pairs because the operator H is invariant under signs and exchanging the two residues in the product. 

Archive crossovers: [March tournament incidence Gram](https://github.com/eliottcassidy2000/math/commit/aa94cb5137dfb59c4b3eb23c2e9225d22a3ca809) (factor a quadratic budget through a marked incidence map); [June crystallographic cyclotomic dimension](https://github.com/eliottcassidy2000/math/commit/8c85fbb5ab16a90872e2fb9cb498fa6a8af92ec4) (finite permitted rotation orders as a structural invariant); [pentagon-fiber Moore Fourier completion](https://github.com/eliottcassidy2000/math/commit/5137459d776fd6081859d7de4914c07dfa60eb8a) (two complementary fivefold characters and exact cyclotomic checks). The present proof supplies a genuine 3/5/12 marked seam dictionary; it does not solve Moore57 or any individual digit problem for pi.
