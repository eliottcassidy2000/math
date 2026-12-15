# Exactly which odd wheels need four sign flips in one period?

The [four-sign reset theorem](https://github.com/eliottcassidy2000/each-problem/blob/798182b4386329ce31d676a7c78a1dc8d8a11ec3/gilbreath/odd-wheel-one-period-four-sign-reset.md) gives a uniform bound for each odd wheel D≥11. The exact worst-case minimum is **three** iff all three conditions hold:
```
3 does not divide D;
no prime p=2 mod 3 divides D to exponent at least two;
D has a prime factor p≥13 with p=1 mod 3, or 49 divides D.
```
Otherwise it is **four**. Thus 13, 49, 65 and 91 are three-flip wheels, while 17, 35 and 325 are four-flip wheels. This is about sign edits, not the number of composite labels.

## The split norm and physical distinctness

Use the original endpoint dictionary: choose distinct phases with given sum S and square-sum Q. A selected zero phase can be omitted without changing those two moments. Where 3 is invertible, center three phases at S/3. The centered triple has coordinates (x,y,−x−y), and the remaining square-sum is 2(x²+xy+y²)=Q−S²/3. This is the Eisenstein norm (take the norm of x+ρy for ρ²−ρ+1=0). The [pinned Pollock chart at norm 91](https://github.com/eliottcassidy2000/math/blob/028c7767c79ef213d2483cfdbf076c2c4109b686/05-knowledge/results/pollock_crt_aligned_contacts_norm91_20261210.md) uses the same split quadratic algebra over 7 and 13; the two distinctness mechanisms are different. In this reset, 13 supplies a globally distinct triple even when 7 cannot supply one by itself.

* Over a split prime p≥13, the centered equation factors into a product of independent linear forms. A nonzero target has p−1 solutions, of which at most six collide (two on each of the three equality lines). For zero target either isotropic line gives nonzero solutions and meets each equality line only at the origin. Thus there are always three distinct phases.
* Over 7 the split norm still supplies a nonconstant triple for every pair of moments. If two values agree mod 7, their next digits can be made different: solve the two linear equations for the group sums of the increments, using that one residue differs from the other group, then split the repeated group's prescribed increment sum into two distinct digits. This yields distinct phases mod 49.
* Any nonconstant solution mod p lifts to higher powers by using two unequal residues as a unit Jacobian minor for (sum, square-sum). An inert prime of exponent one always admits a solution, even though for zero centered norm it is constant: its anisotropic quadratic is a scalar multiple of the norm from F_(p²), surjective onto nonzero field values. No distinctness is needed at those inert factors.

Consequently in the three-flip case solve independently at every primary factor, and combine positions by CRT. Three distinct phases on one factor are enough to guarantee physical distinctness in the full wheel. Two flips cannot suffice for every target: impose S=0 and choose Q with 2Q nonsquare at any prime factor. A pair with this sum would have square discriminant 2Q there, and one or zero phases cannot hit these moments either.

## Why each obstruction really needs four

* At a factor 3, impose S=0 and Q=1 modulo 3. No subset of up to three phases can have these moments even with repetitions across that factor: the residue triple at zero sum is constant or (0,1,2), and its square-sum is 0 or 2. A shorter word can be padded with zeros for this local impossibility.
* At an inert squared factor p², take S=3 and Q=3+p modulo p². A centered triple has norm zero modulo p, so both norm coordinates are divisible by p, contradicting valuation one. A pair would require discriminant 2Q−S²≡−3 mod p, which is nonsquare, and a shorter word also fails.
* In the remaining bad case the only possible split factor is a single 7 (or none), and there is at least one inert prime since D≥11. At every inert factor use S=3,Q=3 so that all three phases coincide mod p. This also excludes a pair or shorter word at that factor. At 7, if present, impose S=3,Q=3+6. The centered split conic of square-sum 6 has six solutions, all permutations of (1,1,−2) or its negative. Indeed those six are distinct as ordered triples and exhaust the nonzero-target solution count. Thus some two phases coincide mod 7 as well as at every inert factor, so they coincide globally. With no 7 all three coincide globally.

The published four-flip construction supplies the matching upper bound. An independent enumeration of the 0-, 1-, 2- and 3-element subsets of nonzero residues on all odd wheels 11 through 201 agreed with the criterion. None of these wheel resets establishes consecutive-prime occurrence or a prime gap bound.
