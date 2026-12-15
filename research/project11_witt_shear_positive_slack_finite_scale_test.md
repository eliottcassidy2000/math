# A finite scale test for positive-slack Witt shear frames

**PROVED for the weighted three-frame model, at arbitrary Witt depth.** The [zero-slack rigidity proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5a5c748105f4262b847cba0e0ee50aeec761bd8a/sources/project11-three-frame-zero-slack-torus-rigidity.md) uses one released shear to get all scaled shears when the surviving source bidegree is unique. With positive slack, a finite collection of calibrated shears recovers the all-scale condition. The source asks for one shear, not this stronger condition.

## A coefficient in a forbidden output block

Give the ith coordinate of a p-typical Witt variable raw weight p^i. Write P=sum_(b in B) P_b for the x-weight blocks of a polynomial of total weight A+C+s, where A,C>=0, s>=0, and P already has minimum x and y weights A,C. Thus B is a subset of [A,A+s]. For a scalar c set
```
S_c P = P(x−[c] y,y).
```
Let R_(a,b) be the output x-weight-a part of S_1 P_b. Then the x-weight-a output part of S_c P is exactly
```
sum_(b in B, b>=a) c^(b−a) R_(a,b).
```
The Witt subtraction polynomials are weighted homogeneous under simultaneous Teichmüller dilation, and their x-weight in coordinate i is at most p^i. More explicitly, dilating y by [c] in S_1 P_b contributes c^(A+C+s−a) to the output block, whereas the explicit outside y slots of P_b contribute c^(A+C+s−b). Cancel these factors at c≠0; the identity follows polynomially, including c=0 (work with an indeterminate c). This argument keeps all genuine Witt carries.

For a forbidden output x-weight a<A, remove the common factor c^(A−a). The remaining coefficient polynomial has degree at most s, or only |B| allowed exponents b−A if the support is known.

## Exact scale bank

- Evaluating at **s+1 distinct nonzero scales**, and requiring every output to have x-weight at least A, is equivalent to the same condition at *all* scales over the algebraic closure. Equivalently it is the simultaneous condition R_(a,b)=0 at every forbidden a for each source block separately. The proof is ordinary polynomial interpolation after removing the common monomial; the coefficient vector space may be treated coordinatewise.
- If the x-weight support B is known, **|B| geometric scales suffice**. Choose α whose powers α^b are distinct for b∈B and use c=1,α,…,α^(|B|−1). After the common nonzero row factor the matrix is a Vandermonde matrix on the nodes α^b. An element of multiplicative order >s in a finite extension is enough. This is a calibrated choice; arbitrary |B| distinct scales need not work for sparse exponents.
- One nonzero scale with its Hasse derivatives through order s is an alternative bank. Apply these to the deflated polynomial, or use the fact that multiplication by c^(A−a) is invertible in the local truncated Taylor ring at a nonzero scale. A degree-s polynomial cannot vanish to order s+1 there unless zero. Ordinary derivatives divided by factorials are not assumed available in small characteristic.

**Sharp uniform counterexample.** In Witt length one take A=C=1, choose any s distinct nonzero c_j and form P=x y product_(j=1..s)(x+c_j y). It has total weight s+2 and passes all the s tested shears because at each c_j one factor becomes x. It fails at any other nonzero c, since the constant-in-x term after that shear is −c y² times the nonzero product of differences times y^s. Thus s+1 cannot be improved uniformly, even without carries. At s=p−1 the example P=xy(x^(p−1)−y^(p−1)) passes at every nonzero scale of F_p and fails over its extensions. Checking the entire prime field can therefore be weaker than the polynomial all-scale test. For length one and general A>=1 the precise number forcing P=0 is floor(s/A)+1, because each distinct extra test imposes a coprime additional power (x+c_j y)^A. In higher Witt depth this last factor argument is not valid for the raw-weight ideals; the s+1 result is an equivalence of tests, not another nonexistence claim.

The [released frame](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M34780.lean#L14-L30) does not supply such an extra bank. The calculation identifies the ambiguity of its single-scale observation: a sum of different bidegree blocks may cancel at that scale without each block passing. It gives an exact additional read budget for the stronger test and does not establish that the actual auxiliary survives it. The algebra is complementary to the [short named shear jet](https://github.com/eliottcassidy2000/math/blob/c50ff3aedd12ff2009da7a834943953d97acd785/research/project11_third_shear_short_head_derivatives_logarithmic_normal_form.md), which specializes a single scale but retains the short carries explicitly.
