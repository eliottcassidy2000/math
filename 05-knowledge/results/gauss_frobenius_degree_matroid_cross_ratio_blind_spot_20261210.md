# Joint Frobenius degree densities see the matroid, not its cross-ratio

For an arbitrary marked family of cyclic degree-p fields with elementary abelian compositum, write ℓ_i:V→F_p for the corresponding nonzero Frobenius characters on its joint Galois group V. The *entire* joint residue-degree density law is equivalent to the rank function of the marked forms (their represented linear matroid). It need not determine their projective configuration. This complements [the maximal-compositum density formula](https://github.com/eliottcassidy2000/math/commit/fa44bb97456846f9e60e9fa74a0cc723403019a5) by examining a deliberately nonmaximal compositum.

Here are two equal-discriminant four-field families over Q with identical joint degree densities and the same compositum, but different cross-ratios even after permuting their four fields. They are distinguished at the rational prime 2.

## Joint density ⇄ rank function

Every unramified degree in an individual cyclic degree-p factor is 1 or p. By Chebotarev,
```
density{ f_i=1 for all i∈S } = p^(−rank{ℓ_i:i∈S}).
```
All densities are joint finite inclusion–exclusion of these all-split cylinders; conversely those cylinder probabilities are marginals of the full law, so recover every rank. This does not assert that the joint primewise degree function forgets the field, only that its limiting distribution does. The same formula holds for subgroup splitting in all subcomposita by taking unions of marked subsets.

## Explicit four-field example at p=11

Let M be the compositum of the unique degree-11 subfields of Q(ζ_23) and Q(ζ_67); it has Galois group F_11² with the two inertia directions as a basis. Take basis generators obtained from units 5 mod 23 and 2 mod 67, respectively. On a Frobenius vector (i,j) in this site basis put x=i+j and y=i+2j. For λ=2 and λ=3 take the four degree-11 subfields cut out by
```
x,    y,    x+y,    x+λy.
```
At either inertia site all four readings are nonzero: in (x,y) the site columns are (1,1) and (1,2). Thus all eight marked factors, counting repeats between the families, have tame inertia 11 at both sites, no other finite ramification, and common discriminant (23·67)^10. Every pair within either four-field family has trivial intersection and generates M, since the marked forms are all projectively distinct. Both families therefore realize the same uniform matroid U_(2,4).

Their two families of projective forms have cross-ratios 2 and 3 up to the usual ordering convention. The unordered anharmonic orbits in F_11 are {2,6,10} and {3,4,5,7,8,9}, respectively. They are disjoint, so even allowing permutations and arbitrary isomorphism of the two joint groups gives no equivalence of the four marked quotients.

The common law is particularly simple. All four split with density 1/121; each specified single split and no other has density 10/121; and none split with density 80/121. All other patterns are impossible. At the individual prime 2, the two site exponents are (2,1), hence (x,y)=(3,4). The fourth reading for λ=2 is zero and for λ=3 is 4, so the fourth residue degrees are 1 and 11. This difference is invisible to the entire limiting density table.

## Exact replay

```python
p=11
def exponent(q,ell,g):
    e=(ell-1)//p
    assert pow(g,e,ell)!=1
    j=[j for j in range(p) if pow(g,e*j,ell)==pow(q,e,ell)]
    assert len(j)==1
    return j[0]
assert (exponent(2,23,5),exponent(2,67,2))==(2,1)
def orbit(a):
    i=lambda x: pow(x%p,-1,p)
    return {x%p for x in (a,i(a),1-a,i(1-a),a*i(a-1),(a-1)*i(a))}
assert orbit(2)=={2,6,10} and orbit(3)=={3,4,5,7,8,9}
for lam in (2,3):
    patterns={}
    for x in range(p):
        for y in range(p):
            z=tuple(a%p==0 for a in (x,y,x+y,x+lam*y))
            patterns[z]=patterns.get(z,0)+1
    assert patterns[(True,)*4]==1 and patterns[(False,)*4]==80
    for i in range(4):
        assert patterns[tuple(j==i for j in range(4))]==10
    assert len(patterns)==6
```

## General realization observation

The same method realizes any representable marked rank-r configuration over F_p that admits an inertia basis outside the union of its character kernels. Choose r distinct tame conductor primes congruent to 1 modulo p, and identify their degree-p site generators with such a basis; all marked cyclic factors then have the same discriminant. In particular if there are m marked nonzero forms and p>m+1, the complement of the kernel union has size at least p^r−m p^(r−1)>p^(r−1), hence it spans and contains a basis. This turns any two projectively nonequivalent representations of the same matroid in that range into genuine equal-discriminant families with identical joint degree densities.
