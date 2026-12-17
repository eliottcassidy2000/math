# Cubic checkpoint rails: which primes can break every intercept?

The [quadratic scope limit](https://github.com/eliottcassidy2000/math/blob/d90c555b5fa6214aa01858f86e51a320c00ee990/research/gilbreath-fixed-stride-prime-wheel-degree-two-boundary.md) uses the fact that 4j² misses a residue at every prime. For a fixed integer polynomial f, the relevant object is the set P(f) of primes at which f induces a permutation on the residue field. The rule is explicit for cubics.

## Wheel test

For exact checkpoints beta+f(j), a finite wheel gives an intercept-uniform length bound **iff** f permutes the residues at some prime of that wheel. If p is such a prime, every p consecutive indices hit a checkpoint divisible by p, whatever beta is (provided the checkpoints under consideration exceed p). Conversely, when each wheel prime misses a residue, CRT chooses an intercept beta for which every j dodges the entire wheel. If P(f) is empty, every finite list of distinct f(j) is admissible, so Dickson's conjecture for linear prime tuples would realize every fixed prefix by varying beta. The polynomial is evaluated at fixed indices here; no conjecture on prime values of a polynomial in j with one fixed beta is being invoked.

For a fixed set of K offsets e_j, having K distinct primes in P(f) suffices to bound the length by the product of those primes: assign one prime to each offset, solve for the index modulo that prime using the permutation, then synchronize the indices by CRT. If P(f) is empty, an unchanging choice of offset already evades each finite wheel; there is no corresponding necessity claim for intermediate counts 1 through K−1.

## Cubic classification and the marked invariant

For f(x)=a x³+b x²+c x+d with a nonzero, put D=b²−3ac. Away from primes dividing 6a, translation and nonzero scaling reduce the map to x³+t x, where t=(3ac−b²)/(3a²). Then it permutes if and only if
```
p | D   and   p ≡ 2 mod 3.
```
This agrees with the [standard classification of cubic permutation polynomials](https://arxiv.org/abs/1805.03097). For a short direct proof, t=0 is the cube-map criterion in the cyclic nonzero field group. If t≠0, a collision at x≠y asks for x²+xy+y²=−t. This nonsingular binary quadratic form represents a nonzero target in p−1 pairs in the split case and p+1 in the anisotropic case. In split coordinates it is a product of two nonzero coordinates; in anisotropic coordinates it is a scaled norm from F_(p²), whose nonzero fibers have size p+1. At most two of these pairs have x=y, so there is a collision for every p>3.

Check p=2,3 by their finite tables. At any other prime dividing a, the reduced polynomial is a permutation exactly when it reduces to degree one: a nonconstant quadratic in odd characteristic has a reflection collision, and a constant cannot permute. Thus unless D=0, the entire prime list is contained in the finite set of divisors of 6aD. If D=0, every p≡2 mod 3 outside those dividing 6a works; hence there is a wheel cap for every fixed finite offset list.

## Same cubic degree, opposite outcomes

- x³−x has no permutation prime: mod 2 and 3 it is zero as a function, and D=3 excludes other primes. Every finite increasing checkpoint list is admissible.
- x³+x permutes mod 3 (it is 2x there), but not mod 2 or any other prime. An exact prime run past 3 has length at most two. The bound is achieved on the first two indices with beta=5: 5,7.
- 4x³ has infinitely many permutation primes (all p>3 with p≡2 mod 3), so any fixed finite offset list has a uniform wheel cap. For a singleton the least obstruction is p=3, since x³=x over F3. Compare 4x², which has no permutation prime. Thus the scope boundary is not between linear and nonlinear as such: the presence of suitable residue permutations is decisive.

This is a local obstruction for marked prime checkpoints. It does not say the primes are consecutive or that Gilbreath hot runs follow a polynomial rail.
