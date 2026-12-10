# The Pollock elliptic curve is an exact two-shift Fermat gap observer

**Status: PROVED** for local residue correlations. Research checkpoint, 2026-12-10. No factorization or primality claim.

[The Fermat gap sieve](fermat_factor_gap_conic_sieve_weil_20261210.md) reduces a probe at an earlier prime to whether x²−2 is a square, including zero, in an affine gap coordinate x. Its one-point density is elementary. The [tetrahedral–octahedral record comparison](https://github.com/eliottcassidy2000/math/commit/49c7440e4296b5ba5b8bf764a279db4bdd507e42) suggests testing whether its actual elliptic curve, rather than just a genus-one analogy, can occur in a two-point gap statistic.

## Exact overlap, including coincident branches

Let q be a prime with q≡1 mod 8, let a²=2 in F_q, and put
`A={x∈F_q : x²−2 is a square, including zero}`.
Write C_q(h)=#{x:x,x+h∈A}. For h≠0,±2a, let B_h be the point-count deviation #E_h(F_q)−(q+1) of the smooth projective curve
~~~
E_h: y²=(x²−2)((x+h)²−2).
~~~
Then, with χ the quadratic character extended by zero,
~~~
4 C_q(h) = q+1+B_h+2χ(h²+2ah)+2χ(h²−2ah).
~~~
At h=0 the answer is (q+1)/2. At h=±2a it is (q+3)/4.

Indeed, write twice the indicator as 1+χ(x²−2)+1_{x²=2}. The two single character sums are −1 (count the split conic), and the two single root terms are 2 each. The mixed root/character sums coincide by x↦−x−h and give the displayed terms. Away from the degenerate shifts the joint root count is zero, and the quartic has two rational infinities, so its affine character sum is B_h−1. At h=2a the product is (x+a)²(x−a)(x+3a). The quadratic sum is −1 but omitting x=−a subtracts χ(−8)=1; the joint root term now contributes 1 and the two mixed sums contribute 2 together. Reflection handles h=−2a.

## Four shifts read the same Pollock trace

If q≡1 mod 24, let ω be a primitive cube root of unity in F_q. At any of the four shifts h=±2aω, ±2aω², the curve E_h is isomorphic over F_q to the Pollock curve
~~~
E: Y²=X(X²+X+1).
~~~
In detail, for general nondegenerate h put L=(h−2a)/h and t=L(x−a)/(x+a). The four branch points a, −a, a−h, −a−h go to 0, ∞, 1, and λ=1−8/h², respectively. After division by (x+a)^4 the coefficient of t(t−1)(t−λ) is (h/(2aL))², so this is the Legendre form without a quadratic twist. At the stated shifts 1−λ is a primitive cube root r. Substitute z=1−t, which changes the cubic sign, a square twist since q≡1 mod 4. Finally X=r z takes the roots to 0,r,r² with r³=1. Thus B_h equals the Pollock deviation B.

Moreover the mixed characters have sum 1+χ(ω−ω²): the two arguments, up to a square multiplier, are ω²+ω=−1 and ±(ω−ω²). Therefore
~~~
4 C_q(h) = q+3+B+2χ(ω−ω²)
~~~
at all four named shifts. Zero-root corrections are essential; the count is of admissible coordinates, not of pairs of square roots. Example: q=274177, a prime divisor of F₆, gives B=62, a=115869, ω=135453, and h=179292. Direct enumeration gives C_q(h)=68561, versus 68545 at the overlapping-branch shift 2a.

## What transfers and what does not

The preserved observable is an exact elliptic point count at the named shifts, not the Pollock representation count or its record tail. Here the trace controls correlation between two *gap candidates* admitted by one earlier prime. At an affine gap scale x=A c+B₀ the shift in c is h/A; CRT can choose one of the four named shifts independently at each selected q≡1 mod 24 and multiply the joint local densities C_q(h)/q over a full period. It says nothing about small positive representatives of that common shift or about actual integer-square hits. The next test is a short-window bound separating these deliberately correlated shifts from random ones. The competing-rail calculations suggest keeping the full local overlap instead of multiplying one-point marginals.

Exact replay for the named Fermat factor (Python 3):
~~~python
q = 274177
a, w = 115869, 135453
assert pow(2, 64, q) == q-1
assert all(q % p for p in range(2, 524))
assert a*a % q == 2 and (w*w+w+1) % q == 0
sq = {x*x % q for x in range(q)}
def chi(x):
    return 0 if x % q == 0 else 1 if x % q in sq else -1
B = sum(chi(x*(x*x+x+1)) for x in range(q))
def overlap(h):
    return sum(chi(x*x-2) >= 0 and chi((x+h)**2-2) >= 0 for x in range(q))
assert B == 62
assert 4*overlap(2*a*w % q) == q+3+B+2*chi(w-w*w)
assert overlap(2*a) == 68545
~~~
