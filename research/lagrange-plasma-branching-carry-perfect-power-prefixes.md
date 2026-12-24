# Odd perfect-power starts do not thin the branching finite-prefix exponent

Use the [explicit 4/5 carry loops](https://github.com/eliottcassidy2000/math/blob/49d348cc47719edc6fc1a205e2f9659e9f85057d/research/lagrange-plasma-eleven-step-branching-carry-counterexample.md). The physical initial line is
```
q y − p x = C,    C=17(p+q)+128k=951241723060700728702323,
p=50874864381384696707072, q=4403985211754027018563.
```
Here x is the plus start; we require x=A^e for an ordinary positive integer base A and fixed positive exponent e. No constraint that y also be a power is imposed.

**Exact menu.** No even exponent works even for one loop. For odd e, either every finite A/B loop word has a lift with plus start a perfect e-th power, or none do. The full-menu condition is
```
gcd(e,q−1) in {1,3}.
```
Thus cubes work, with exactly three residue lanes for the positive base of every finite word; fifth powers work with one. Exponents divisible by 307, 389 or 6146199101448949 never work. For the admissible exponents the count of bases A≤X meeting the critical finite clock B=floor(log_Q(X/(128q)))−4 is Θ(X^s), s≈0.0202891 as without the power restriction. This count shifts to an exponent s/e if expressed in the *plus start height* A^e≤Y at B=floor(log_Q(Y^(1/e)/(128q)))−4. No fixed perfect-power start with an infinite trace is supplied.

## Local proof and primality certificate

A prescribed loop word of total L macro blocks fixes x modulo 128Q^L by the closed normalized w=(x+17)/128 residue test. All prescribed odd x are 15 mod 32, hence not squares. In the odd unit group mod 128Q^L, raising to odd e is an automorphism, so it gives exactly one base root. The affine line independently forces x=4231829539659792416887 mod q, a nonzero residue, by solving p x+C=0 mod q.

The exact group order is
```
q−1 = 2·3·307·389·6146199101448949.
```
For this residue x_*, x_*^((q−1)/2)=x_*^((q−1)/3)=1 mod q, while the analogous powers for each of the other three prime divisors are not 1. Consequently its order is exactly (q−1)/6. In a cyclic group of size q−1, it is an e-th power iff gcd(e,q−1) divides 6, with exactly gcd(e,q−1) roots. CRT with the one dyadic root proves the menu. Any resulting base residue has arbitrarily large positive representatives and therefore a positive y, and the [finite-prefix lifting theorem](https://github.com/eliottcassidy2000/math/blob/f117ab9f66cc3b1d82b14633aa61f1bbdd1761e1/research/lagrange-plasma-branching-loop-integer-prefix-supply.md) makes the minus word literal.

Primality and order replay, Python 3 with the standard elementary Pocklington criterion (for a prime divisor r of n−1 exceeding sqrt(n), one witness suffices):
```python
from math import gcd,isqrt
q=4403985211754027018563
r=6146199101448949
s=30128426967887
u=44563537
for z in [u,307,389]:
    assert all(z%d for d in range(2,isqrt(z)+1))
for n,b in [(s,u),(r,s),(q,r)]:
    assert (n-1)%b==0 and b*b>n
    assert pow(2,n-1,n)==1
    assert gcd(pow(2,(n-1)//b,n)-1,n)==1
x=4231829539659792416887
p=50874864381384696707072
C=951241723060700728702323
assert (p*x+C)%q==0
assert q-1==2*3*307*389*r
for z in [2,3,307,389,r]:
    assert (pow(x,(q-1)//z,q)==1)==(z in [2,3])
```

Distinct incomparable prefixes give disjoint base lanes. Each lane has stride 128qQ^L, and each word has the same fixed number of lanes. The same 4/5 prefix recurrence counts base lanes, while the sampling cutoff above makes each stride at most X. This proves the stated exponent uniformly in the fixed admissible exponent (the power operation's residue permutation changes positions, not the number of lanes).

Random Plasma draw: [marks on geometric progressions, L1–60](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/geometric_progressions.tex#L1-L60) studies completed marks `floor(t q^k)` at varying k; neither it nor the finite prefix permutation equates completed marks with residue words. Also resumed [polynomial samples L341–422](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L341-L422), separation of repeated-monomial frequencies, not the whole proof. Three archive draws: [527 composition](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session173_modular_clocks_20261103/counts527/RESULT.md#L22-L50) separates determining counts from knowing each coefficient, [marked corner quotients](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session170_holonomy_homotopy_20261103/metagraph_topology/NOTE.md#L34-L57) keep fiber multiplicity, and [Cayley–Dickson sign kernels](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session168_computational_structures_20261103/cayley_dickson/NOTE.md#L24-L52) keep the surviving kernel directions after projection. None gives simultaneous perfect powers on both rails. [Cauchy's primitive-return phase screen](https://github.com/eliottcassidy2000/each-problem/commit/b58cf56b1395f671795b907f0ed6c435e4ec749d) provides the related role of a fixed local obstruction, despite being about a different arithmetic object.
