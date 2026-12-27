# Improved univariate p-adic fiber stabilization under constant derivative valuation

Let f in Z_p[X] have v_p(f'(x))=L finite, the same for every x in Z_p.
For L>=1 write nu=v_p(2), s=ceil((L+1)/2), r=s+nu.
Then the full finite fiber histogram stabilizes by precision

    K = L + ceil((L+1)/2) + v_p(2).

This improves the isotropic 2L+1 Smith bound in dimension one
(approximately 3L/2 rather than 2L). The examples below show
sharp precision 2 at odd p, L=1, and sharp precision 5 at p=2,L=2.
The result does not assert that the bound is sharp for every L,
nor claim a uniform multidimensional improvement.

## Proof: constant derivative valuation controls the quadratic jet

Expand at an arbitrary physical source x:
f(x+h)=sum_{j>=0} c_j h^j, c_j in Z_p, v_p(c_1)=L.
Evaluate the derivative at x+p^s t. Since 2s>=L+1,

    f'(x+p^s t) = c_1 + 2c_2 p^s t mod p^(L+1)

for every t in Z_p; all terms from j>=3 vanish at this precision.
The constant valuation forces v_p(2c_2)+s>=L+1. Indeed if it were
<L, taking t=1 would yield a derivative of too low valuation;
if it were exactly L, choose t modulo p to cancel the unit
c_1/p^L, producing too high valuation. Thus
v_p(c_2)>=L+1-s-nu.

On the source ball x+p^r Z_p, divide the nonlinear expansion by
p^r c_1:

    f(x+p^r h)=f(x)+p^r c_1 [h+sum_{j>=2} c_j p^((j-1)r)/c_1 h^j].

The j=2 coefficient has valuation >=r+L+1-s-nu-L=1.
For j>=3 its valuation is >=(j-1)r-L>=2s-L>=1.
Hence the bracket is h+p times an integral polynomial, a bijective
isometry of Z_p (solve by contraction). The image of this NAMED
source ball is exactly f(x)+p^(L+r) Z_p. This calculation is
uniform in x. At each k>=K every compatible source r-ball gives
exactly p^L congruence preimages modulo p^k and one physical Z_p
preimage. Thus the entire fiber histogram and its image density
are obtained by the fixed target residues modulo p^K and stabilize
there. This uses the physical constant-valuation hypothesis; a
formal nonzero but varying derivative is not sufficient for this
particular quadratic-jet argument.

For L=0 the usual unit-derivative radius-one proof yields K=1.

## Odd prime, L=1: sharpness at K=2

For any odd p define

    f(x)=p x + x^(p(p+1)) - ((p+1)/2) x^(2p).

Its derivative is p times
1+(p+1)(x^(p(p+1)-1)-x^(2p-1)), congruent to 1 modulo p
for every x (the exponents differ by p(p-1), and both are
positive). Thus v_p(f')=1. Modulo p its map is x^2/2:
paired opposite nonzero residues have the same value.
For x not zero modulo p, compare x and p-x modulo p^2.
The two even powers in f agree modulo p^2 under this reflection
because both exponents are multiples of p and even; the linear
terms differ by 2px modulo p^2, which is nonzero. Consequently
the two source classes separate at precision 2, and each is
mapped to its own target class modulo p^2. At precision 1 the
image has (p+1)/2 residues; at precision 2 it has p residues
(each with p literal preimages). The histogram has changed,
so precision 2 is genuinely required. By the theorem it then
stabilizes for every deeper modulus.

## Dyadic L=2: sharpness at K=5

Consider the integral polynomial

    f(x)=60x-45x^2-5x^3+60x^4-33x^5+5x^6.

Its derivative factors as

    f'(x)=15[4+x(x-1)(x-2)(x-3)(1+2x)].

The product of four consecutive integers is divisible by 8,
so v_2(f'(x))=2 for every Z_2 input.
At modulus 16 the occupied residues are 0,10,12,14, each with
four preimages. At modulus 32 they are 0,10,28,30, each with
eight preimages. Thus the image density drops from 1/4 to 1/8
on the fifth bit; the theorem has K=2+ceil(3/2)+1=5,
so this is a sharp L=2 example, independent of the earlier L=1
example f(x)=2x+[x(x-1)]^2. For k>=5 the histogram is exactly
0-fibers 7*2^(k-3) and 8-fibers 2^(k-3).

The elementary enumeration is reproducible:

```python
def f(x):
    return 60*x-45*x*x-5*x**3+60*x**4-33*x**5+5*x**6
from collections import Counter
for k in range(1,9):
    Q=2**k; h=Counter(f(x)%Q for x in range(Q))
    print(k,Counter([0]*(Q-len(h))+list(h.values())))
```

The broader multidimensional named Smith-chart stabilization is
a separate theorem: there the derivative determinant controls a
volume factor, but not necessarily each individual quadratic
direction. This univariate improvement comes precisely from the
impossibility of a linear perturbation of the derivative unit
crossing through zero modulo p. It retains physical source balls,
not just the abstract determinant, as in the earlier
[modular spectral reconstruction](https://github.com/eliottcassidy2000/math/commit/f9b939d91150c98bd28b725e239c139a1ac798e3).
No global Jacobian conjecture result is claimed.
