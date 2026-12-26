# Singular paired forward/reversed Collatz numerator counts at every p-adic depth

Continue the Plasma paired-word test, distinct from inverse traversal of a single cycle. On a ray modulus dividing D=2^E−3^k put z_i=2^{g_i}/3^i (z_0=1). A word and its reverse both closing integrally require F=1+Σ z_i=0, G=1+Σ z_i^{-1}=0. The free cumulative-exponent bank above the CRT lift base is the relevant ambient domain; an imposed palindrome is not a free bank. This note computes the missing singular strata, without assuming actual positive integer cycles.

Let p≥5, k≥4, n=k−1, d=k−2. Rank drop at a common zero mod p occurs precisely for z_i=ε_i∈{±1} and S=1+Σ ε_i≡0 mod p. Indeed, proportional Jacobian rows give z_i² constant, so write z_i=ε_i z; both equations imply z²=1. The ambient singular residue count is the count of sign vectors with S≡0, then restricted to actual 2-power cosets.

## Full singular local count

Work in Z_p and use t=−1/(S−1), a unit congruent to 1. The center z_i=ε_i t lies exactly on F=0, and there G=C=1−(S−1)²=2S−S². All lifts of the residue with F=0 mod p^a, a≥2, have the unique form
    z_i=ε_i t+p x_i,  Σ x_i=0 (mod p^{a−1}).
Use x_n=−Σ_{i<n}x_i, so d free residues. Expansion of G is exact:
    G=C+p² H_1(x),
    H_b(x)=t^(−3) Σ ε_i x_i²/(1+p^b ε_i x_i/t).
(The linear term vanishes.) All denominators are units. If p²∤S, there are no lifts even to p², since p²∤C. Otherwise put c=−C/p². To count G=0 mod p^a, solve H_1(x)=c mod p^(a−2) and multiply by p^d for the unused digit of x.

For all b≥1, H_b reduces mod p to Q(x)=Σ ε_i x_i² on Σ x_i=0. Its Gram matrix in the eliminated coordinates is diag(ε_1,...,ε_d)+ε_n J; its determinant is (Π ε_i)(Σ ε_i)=(-1)^(number of negative signs+1) mod p, so Q is nondegenerate. Therefore the only residue with vanishing gradient is x=0. Every other solution lifts by exactly p^(d−1) per digit. On the zero residue one has the exact relation H_b(p y)=p² H_(b+1)(y). Let Z_m(c) count solutions modulo p^m; this count is independent of b, by induction, with
    Z_0(c)=1,
    Z_1(c)=# {x mod p: Q(x)=c},
    Z_m(c)=(Z_1(c)−1_(p|c)) p^((d−1)(m−1))
                  +1_(p²|c) p^d Z_(m−2)(c/p²),  m≥2.
When the last coefficient is zero the recursive term is omitted. This works also for sign patterns whose integer S is nonzero but divisible by p²; their target c has valuation v_p(S)−2. Thus there is no blanket extra rank-two factor on the entire singular residue.

## Balanced signs are split; k=4 is the critical case

For even k<p, all singular signs have S=0 and exactly k/2 minus signs. Their number is binom(k−1,k/2), before actual power-coset restriction. The determinant sign is (-1)^(k/2+1), so in even dimension d=k−2 we have χ((-1)^(d/2)det Q)=1, i.e. the form is split. The elementary finite-field hyperbolic-plane count gives
    Z_1(0)=p^(d−1)+(p−1)p^(d/2−1).
For a≥2 each balanced singular residue thus contributes exactly p^d Z_(a−2)(0) lifts above mod p, with the recursion above.

In dimension two (k=4), Q is a split plane; Z_m=(m+1)p^m−m p^(m−1) (including m=0 interpreted as 1). Hence the singular residue has exactly
    p^a ((a−1)−(a−2)/p)
simultaneous lifts to p^a. Compared with p^(a−1) nonsingular lifts this is an unbounded linear-in-a enhancement. For even k≥6, dividing the recurrence by p^((d−1)m) leaves geometric factor p^(2−d)<1; the ratio to p^((k−3)(a−1)) is bounded for fixed p,k. The anomalous linear factor at four odd sites is genuinely a split crossing, not a persistent loss of one entire independent digit.

A direct four-site observation: with F=0 the monic cubic having roots z_1,z_2,z_3 factors as (X+1)(X²+e_2) when G=0 (since e_3=−e_2). Over a field one of the three sites is exactly −1; over composite or prime-power rings the product can vanish without any factor vanishing. This is precisely why singular high lifts need the physical valuation ledger, not a field factorization applied to a ring.

## Replay

544666 exact unit-residue checks, eliminating the last site by F, for the listed balanced sign chart. All sign permutations have the same count. No physical gap-height, total-exponent, or independent-reverse assumption inferred from a scalar residue count.

```python
from itertools import product
def Z(p,d,m):
 if m==0:return 1
 z=p**(d-1)+(p-1)*p**(d//2-1)
 if m==1:return z
 return (z-1)*p**((d-1)*(m-1))+p**d*Z(p,d,m-2)
rows=[(5,4,2),(5,4,3),(5,4,4),(7,4,2),(7,4,3),(7,4,4),(11,4,3),(5,6,2),(5,6,3),(7,6,2)]
N=0
for p,k,a in rows:
 d=k-2; M=p**a
 eps=[-1]*(k//2)+[1]*(k//2-1)
 inv={u:pow(u,-1,M) for u in range(1,M) if u%p}
 hits=0
 for x in product(range(p**(a-1)),repeat=d):
  z=[(e+p*j)%M for e,j in zip(eps,x)]
  z.append((-1-sum(z))%M)
  assert z[-1]%p==eps[-1]%p
  hits+=(1+sum(inv[u] for u in z))%M==0
  N+=1
 assert hits==p**d*Z(p,d,a-2)
assert N==544666
for p in (5,7,11,13):
 for a in range(2,12):
  assert p*p*Z(p,2,a-2)==p**a*(a-1)-p**(a-1)*(a-2)
```

## Named archive links

- [Period-norm reduction](https://github.com/eliottcassidy2000/each-problem/commit/06469d326b35ebf305769cf3e9cc73b786c19cee): base coset admission precedes lifting. At a non-Wieferich prime with freely lifted power variables, the local counts apply directly; higher anchored bases must retain their particular digit cells.
- [Path versus cyclic recurrence](https://github.com/eliottcassidy2000/math/commit/b84afeba39c2e1176522ec348463ce1393e2ee13) keeps cycle rotation distinct from a second physical receipt.
- [Varying restriction kernel](https://github.com/eliottcassidy2000/math/commit/dfdb9be32c9f40a69a22b16ca304561a69c0d261) and [split/ramified/inert classes](https://github.com/eliottcassidy2000/math/commit/a257763a97eea094c81680e039379ffbc7a950a1) separate singular strata and quadratic splitting. [Period vs cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) is the broader distinction between an exact phase and a reduced numeral.
- The conditional rank-two free-bank equation uses an added reversed-forward closure. It is not a necessary second test for an ordinary Collatz cycle and does not settle Collatz or Gilbreath.
