# Pass 153/223 — all multinacci tensor components, partition-and-parity reading

Manifest 000138 title only. Independent arithmetic dynamics and group theory. Builds on [joint root field transitivity](https://github.com/eliottcassidy2000/math/commit/a9249f25185d1a426acc72af68e349b6ba29d987).

## Exact orbit theorem
For finitely many even degrees d>=4, form tensor of h_d copies of root field E_d=Q(beta_d). Over a splitting field its coordinates are all root tuples. For each degree, record the set partition pi_d of its h_d named occurrences into equal-root blocks; let r_d be its block count, <=d. Order the blocks by least occurrence index. The corresponding assignments have falling-factorial size (d)_r. Labeled partitions are intrinsic, not just their block-size multisets.

The joint Galois group H contains product A_d (proved in pass148); its image W in the product of sign bits is precisely the dual subgroup of all rational square-class relations among discriminants D_d. Indeed the sign character on each splitting field acts on its Vandermonde, a square root of its discriminant. The fixed field of the product alternating kernels is the compositum of these quadratic fields. Thus H is the full inverse image of W under the sign map.

If r_d<=d−2, alternating permutations are transitive on assignments: parity of any transport can be changed by swapping two unused roots. If r_d>=d−1, the assignments split into exactly two equal alternating orbits, distinguished by parity of the unique permutation transporting an ordered reference assignment (for d−1, uniquely extend to the missing root). Let J={d:r_d>=d−1}, s=|J|. The number of field factors of the rational tensor with that partition pattern is
2^(s−rank(W projected on J)).
Each has degree product_d (d)_(r_d) divided by that number: product alternating acts transitively on each parity class, and W translates the parity classes in cosets of its projection. Every pattern is realized. This gives the full irreducible component dictionary and explains why the earlier same-root component needed no discriminant-independence assumption.

## The actual first twenty even degrees
From g_d=(x−1)f_d=x^(d+1)−2x^d+1 and g'_d=x^(d−1)((d+1)x−2d), the resultant formula gives
D_d = (−1)^(d(d+1)/2) ((d+1)^(d+1)−2^(d+1)d^d)/(d−1)^2
for even d. The denominator removes the resultant factor f_d(1)^2. For d=4,6 this yields −563,205937.

The 20 discriminant square classes for d=4,6,...,42 are independent, with explicit Legendre matrix certificate. Each listed odd prime avoids all discriminants, and its bit mask records nonsquare values in increasing d order (low bit d=4):
[[3,699050],[13,934904],[17,357412],[19,144094],[23,308264],[29,618543],[31,24109],[41,31007],[43,564853],[47,1047274],[53,63263],[59,509236],[61,389840],[67,306146],[73,43409],[79,208251],[83,102967],[89,878649],[97,77017],[101,270678]]
These 20 masks have rank 20 in GF(2). A square product must have Legendre +1 at every listed prime, so no nontrivial product is a rational square. Therefore the *full splitting fields* for Ducci widths 5,7,...,43 are jointly linearly disjoint and every partition pattern gives one component, including saturated ones. No universal independence of discriminants is asserted.

Exact replay (Node/JS, integers only):
```js
const D=[];for(let d=4n;d<=42n;d+=2n){let x=((d+1n)**(d+1n)-2n**(d+1n)*d**d)/(d-1n)**2n;if((d*(d+1n)/2n)%2n)x=-x;D.push(x);}
const pairs=[[3,699050],[13,934904],[17,357412],[19,144094],[23,308264],[29,618543],[31,24109],[41,31007],[43,564853],[47,1047274],[53,63263],[59,509236],[61,389840],[67,306146],[73,43409],[79,208251],[83,102967],[89,878649],[97,77017],[101,270678]];
const basis=new Map();for(const [p,expected] of pairs){const P=BigInt(p);let m=0;for(let i=0;i<D.length;i++){let x=((D[i]%P)+P)%P,a=1n,e=(P-1n)/2n;if(x===0n)throw Error("bad prime");while(e){if(e&1n)a=a*x%P;x=x*x%P;e>>=1n}if(a===P-1n)m|=1<<i;}if(m!==expected)throw Error("mask");while(m){let j=31-Math.clz32(m);if(basis.has(j))m^=basis.get(j);else{basis.set(j,m);break;}}}if(basis.size!==20)throw Error("rank");
```

## Local prime-good criterion
For a prime p dividing k_d=d−1, beta=1 is a simple root of f_d mod p, hence precisely one conjugate beta has v_p(beta−1)>0 in a fixed algebraic p-adic closure, with value v_p(k_d) by norm. All others have valuation zero. The factor k_d/(beta−1) is integral at every embedding and a unit only at this root. Therefore a field component can be p-good (a unit for the product multiplier at some embedding) iff r_d=1 for *every* d with p|k_d. Necessity: two distinct roots cannot both be that unique local unit. Sufficiency: using product alternating transitivity choose the one-root block at all required degrees simultaneously, preserving the component's other parity labels; degrees with p not dividing k_d impose no restriction. This is a precise partition/prime-cover dictionary.

Roots: [Apollonius parity cube](https://github.com/eliottcassidy2000/math/commit/0fe0607cc7c2fcbf96666ac516a37f1b59e9a207), [partition-OCF correspondence](https://github.com/eliottcassidy2000/math/commit/146b7752ecb3b83cd8fbd742ad015d948df1cd93), [cyclotomic sign sensors](https://github.com/eliottcassidy2000/math/commit/12eb17e5dcb5fcc0947d5042e3ccc652828c0b70). This is the arithmetic analogue of peer Hadamard's named ternary substitution topology: the equality partition is necessary, and at saturation a hidden orientation can survive the quotient. Next exploit the orbit dictionary for antisymmetric and exterior tensor heights.
