# Exact four-flip count on 3-power wheels

The [three-flip census](https://github.com/eliottcassidy2000/math/blob/c6d05d895d9dbb6c08887beddbb3f17c26b2932d/research/gilbreath-wheel-three-flip-endpoint-census.md) uses a general finite sum at ramified powers of three. For D=3^a and a≥3, there is a closed count:
```
# four-flip endpoints = 3^(2a−2) + 3^(a−1)(3^(a−1)−1)/2.
```
For a=2 the count of endpoints with no realization by at most three flips is 13 (the general four-flip existence theorem cited in the prior census applies to odd D≥11). For a≥3 the limiting fraction is 1/6.

An endpoint specifies S=x+y+z and Q=x²+y²+z²; distinct phases may include zero, which costs no effective flip. The prior census shows that the only extra possibility missed by distinct triples is the singleton Q=S².

## The unramified endpoint charts modulo three

If 3∤S, any Q has a triple modulo three consisting of exactly two equal residues and one different residue. The sum and the square-sum gradients are independent. Lift to modulus nine, choosing opposite changes on the two equal components to make them different modulo nine; among three choices at most one fails. Continue by smooth lifting, preserving all inequalities already witnessed modulo nine. If S≡0,Q≡2 mod 3 the three residues can be pairwise distinct initially and lift smoothly. If S≡0,Q≡1 mod 3 there is no triple and no singleton, yielding 3^(2a−2) failures.

## The ramified chart and distinctness

In the remaining case write S=3c and translate the triple to (c+u,c+v,c−u−v). It must satisfy
```
u²+uv+v² = C := (Q−3c²)/2,    C≡0 mod 3.
```
This is the norm in the ramified Eisenstein quadratic extension of Q₃. Its ramified uniformizer has norm 3, and the residue of the norm of a unit is a square, so every nonzero representable C has leading unit 1 modulo 3. Conversely a unit 1 mod 3 has a square root. Below are explicit distinct triples for every such C when a≥3. They also prove sufficiency without requiring a norm-lifting theorem.

* If C=0, use (u,v)=(3^ceil(a/2),0). If v₃(C)=2t<a, choose a square root of C/3^(2t) and take (u,v)=(3^t times that root,0). In both cases the three translated phases are distinct.
* If v₃(C)=2t+1<a, let U=C/3^(2t+1), and solve in the scaled variables u',v'. Put L=a−2t. When L≥3 choose u'−v'=9 and (u'+v')²=4U−27 mod 3^(L−1), which has a unit root. Then 4(u'²+u'v'+v'²)=3(u'+v')²+(u'−v')²=12U mod 3^L. The two other pair differences have valuation one because u'+v' is a unit. When L=2 and t≥1, start with u'=v'=sqrt(U), and change one by 9. This does not alter the norm mod nine, separates the equal pair modulo 3^(a−t), and leaves the other pair differences of valuation one. Multiplying by 3^t thus gives three distinct phases modulo the original D.

A singleton has C=3c², so never rescues a bad norm. For each of the 3^(a−1) choices of S divisible by three, the number of nonzero multiples of three with leading unit 2 is Σ_(v=1)^(a−1)3^(a−v−1)=(3^(a−1)−1)/2. This proves the count. At a=2 the good odd-valuation chart C=3 forces three equal residue classes mod three but cannot give distinct phases: a norm of valuation exactly one forces u≡v≠0 mod 3, so the common residue is nonzero, and all three distinct representatives in that class would sum to three times it mod 9, contradicting centered sum zero. Two of the three such endpoints are rescued by a singleton, leaving the one extra failure. Direct enumeration agrees for a=2,3,4,5: 13,117,1080,9801.

This is a statement about the least number of sign flips on a full wheel, not a cost for bad intermediate labels or a prime occurrence result.
