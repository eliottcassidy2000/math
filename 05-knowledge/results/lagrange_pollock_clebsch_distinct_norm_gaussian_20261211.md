# The Clebsch secant Gaussian law holds on distinct Pollock norms

Let
```
F(u,v)=325u⁴−70u³v−169u²v²−28uv³+52v⁴
```
be [Hadamard's positive definite secant quartic](https://github.com/eliottcassidy2000/math/commit/69d27df255de62f5f1e7ae05cb11127ee084cc2b). Take all distinct values ≤D from positive primitive u,v≡1 mod 3630, excluding the finite bad slopes of the secant construction. Choose an integer **uniformly from this value set**, not by sampling an input pair. For a quadratic field L not contained in K=Q(√−679,√−406), count good rational primes that split in K, are inert in L, and divide the chosen value exactly once. Then
```
(count − (1/2)log log D) / sqrt((1/2)log log D)
```
converges to a standard normal. For a finite list of such fields the joint law is Gaussian, with correlation one if the two restrictions to K-split primes agree and one-half otherwise. For example, over the same patch, two fields representing different nontrivial restrictions on that split set share half their limiting variance. This extends [the parameter-pair law](https://app.slack.com/archives/C0CR5PHT4LR/p1796967061047259) to equal weight on the distinct marks. It does not cover all integer points of the Clebsch surface or unrestricted Pollock.

## Why parameter weighting becomes irrelevant

The rational linear automorphism group of this quartic is exactly {I,−I}. Here is an explicit certificate that also distinguishes projective and linear symmetries.

For the monic polynomial obtained by y=325u/v, the elementary symmetric coefficients are
```
e1=70, e2=−169·325, e3=28·325², e4=52·325³.
```
The pair-product resolvent has three distinct rational roots R=−73125,84500,−66300. For a partition of the four roots into two pairs with sums s,t and products P,Q, R=P+Q and the corresponding square (s−t)²=e1²−4(e2−R) is respectively −67900,562600,−40600. These pair-sum differences recover the individual roots by linear combinations using e1. Their independent square classes yield exactly K, and the resulting Galois action on four roots is the regular Klein four group (the group preserving all three partitions and of order four). Every rational projective automorphism permutes the roots and commutes with that action; the centralizer of the regular abelian group is the group itself. A projectivity fixing all roots is the identity.

For each of the three possible nonidentity pair swaps, write its matrix in monic y-coordinates as
```
[ a  b ]
[ 1 −a ].
```
The two exchange equations say a s+b=P and a t+b=Q. Hence a=(Re1−2e3)/(s−t)² and b=(R−ae1)/2. This yields respectively (325/2,−42250), (0,42250), (260,−42250). The absolute determinants have square classes 15, 10, and 6. No rational rescaling of any of them has determinant ±1, as a linear automorphism of a positive definite form must (it preserves the finite nonzero area of its unit sublevel). Thus the nontrivial projectivities do not lift, and the only linear automorphisms are ±I. The computation does not assume the full geometric projective automorphism group is rational.

By [Stewart–Xiao, Lemma 2.4](https://arxiv.org/pdf/1605.03427), all but o(√D) integer pairs of value at most D give essentially represented values, meaning all integral representations lie in one rational-automorphism orbit. For this quartic, such a value has only the two opposite integer pairs. It can therefore have at most one positive pair in our patch. The positive primitive congruence patch inside F≤D contains Θ(√D) pairs (ordinary lattice and Möbius counting), and removing finitely many slopes changes it by O(D^(1/4)). Passing from the uniform measure on its pairs to the equal-weight measure on its distinct values consequently changes the law of **any function of the value** by o(1) in total variation: the essential part is a bijection, and both normalizations lose only o(√D) mass on the exceptional part.

## The Gaussian law on the bounded-norm region

For completeness the existing parameter argument works on F≤D rather than just a square box. Put H=D^(1/4); the rescaled positive quartic sublevel is bounded with piecewise smooth boundary. Each residue class mod q in a fixed dilation has the usual area/q² main term, with error O(H/q+1) uniform in the residue. Ignore the finite bad primes, including the patch modulus and those of the fields. At a split good prime there are four simple projective roots of F. On primitive residue pairs the chance of exact valuation one is 4/q+O(q^(−2)); the same leading term holds before imposing the gcd at q. This follows by lifting a simple projective root modulo q² and excluding its single zero lift. The character selection has prime density 1/8; the intersection of two different restrictions has density 1/16, because the two nontrivial characters on the K-split prime classes are independent over F₂ when distinct. Prime harmonic sums in these fixed progression classes give respective means/covariances differing from (1/2)log log H and (1/4)log log H by bounded terms.

Use the [Erdős–Kac moment method](https://arxiv.org/abs/math/0606039) with Y=H^(1/(log log H)^(1/4)). For any fixed moment order k, products of tests have CRT modulus at most a fixed multiple of Y^(2k)=H^o(1). Summing the residue errors over the modulus and all O(Y^k) prime tuples gives normalized error H^(−1+o(1)). Thus the moments agree with the independent local model after normalization. In that model the variances diverge logarithmically, and the sum of bounded centered independent vectors has the stated Gaussian limit (equivalently expand each fixed linear combination's moments). Primes above Y contribute O(log D/log Y)=O((log log H)^(1/4)), negligible even pointwise on the normalizing scale. Replace log log H by log log D at a bounded cost.

To impose true primitivity on an elementary lattice proof, first impose no common prime divisor through a fixed cutoff. Those local tests merely enlarge the fixed modulus and only affect finitely many counted primes. Outside that cutoff, the fraction with a larger common prime factor is O(1/cutoff)+o(1), by summing O(H²/q²+H/q+1) over potential common primes q≤O(H). Let the cutoff grow after D. This proves the parameter-pair CLT with the required fixed congruence and true gcd, then the preceding orbit calculation transfers it to the claimed distinct-value law. The same argument permits another fixed parameter or value congruence as long as the surviving patch has positive lattice density.

## Exact arithmetic replay

```javascript
const e1=70n,e2=-169n*325n,e3=28n*325n**2n,e4=52n*325n**3n;
const data=[[-73125n,-67900n,325n,2n,-42250n,15n],
 [84500n,562600n,0n,1n,42250n,10n],
 [-66300n,-40600n,260n,1n,-42250n,6n]];
for(const [R,Q,A,D,B,c] of data){
 const P=R**3n-e2*R**2n+(e1*e3-4n*e4)*R-(e1**2n*e4-4n*e2*e4+e3**2n);
 if(P||Q!==e1*e1-4n*(e2-R))throw Error("resolvent");
 if(A*Q!==(R*e1-2n*e3)*D||2n*D*B!==R*D-A*e1)throw Error("involution");
 const t=A*A+B*D*D;
 if((t<0n?-t:t)!==c*65n**2n)throw Error("squareclass");
}
console.log("three involutions have determinant absolute squareclasses 15,10,6");
```

* [Clebsch marked symmetries](https://github.com/eliottcassidy2000/math/commit/fb17d652943d93d72256ee02703ba0429b747725) distinguish graph symmetries from lifts to projectivities. In the binary quartic patch a similar distinction is between a root permutation, a rational projectivity, and a linear symmetry of the fixed norm.
* [Frobenius sign strata](https://github.com/eliottcassidy2000/math/commit/1b0d2d3c48eaa3b82d7e348e73b0eaf6d9a33d72) keep shared character data before averaging. Here that choice controls which inert-prime obstructions have correlation one and which only one-half.
* [The spectral observer's Galois grouping](https://github.com/eliottcassidy2000/math/commit/faf4050e9b27564fcef47ea70c4fd0b8a646c876) is another instance where conjugate coordinates are not independent readouts.
