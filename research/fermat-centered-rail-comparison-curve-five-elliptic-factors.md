# Three centered square tests give a genus-five comparison with five elliptic factors

The [mixed-rail root tree](https://github.com/eliottcassidy2000/math/blob/b0c811d4b557db3c2e8bf26b20ba459a990f6cfd/research/fermat-mixed-rail-root-trie-exact-local-density.md) preserves common roots and derivative signs at each prime. There is also a concrete algebraic comparison object for the **centered** rail. It realizes all local tests using the same parameter, and for three steps its zeta calculation splits unusually far. This does not identify it with an absolute shtuka or force the centered rail on actual Fermat offsets.

Put F(x)=1+2Mx−x², with M an integer power of 2, and s=3/4. For distinct scales c_i=s^i define the simultaneous curve by y_i²=F(c_i x). Over characteristic zero all branch pairs are disjoint: the roots of F have opposite real signs and positive dilation cannot identify two different roots or one root with a differently scaled copy of itself. Thus their squareclasses are independent in the rational function field after passing to an algebraic closure. The smooth projective curve of m such tests is geometrically connected, a degree-2^m cover of P¹, of genus
```
                         1 + 2^(m−1)(m−2).
```
Indeed there are 2m finite branch points of index two, no geometric branching at infinity, and the formula is Riemann–Hurwitz. All y_i are tests on the very same x. For m=3 this is genus five. The point x=0 is a simultaneous square, so centered tests do not by themselves give an empty local or global chart; marked mixed affine rails need not carry this point.

## Exact collision support

For distinct scales a,b, the pair resultant (up to sign) is
```
       (a−b)^2 [ (a+b)^2 + 4M²ab ] .
```
This follows by subtracting F(ax) and F(bx), which makes a common root, when a−b and a+b are nonzero, equal to 2M/(a+b), and by direct resultant expansion (the polynomial identity also covers the limiting values of a,b). Thus apart from 2,3 and the divisor primes of M²+1, all possible branch collisions between rail indices distance d are on
```
       (4^d−3^d) [ (4^d+3^d)^2 + 4M²·12^d ] .
```
At other primes the tests have disjoint geometric branch sets and only single-root leaves in the [exact root trie](https://github.com/eliottcassidy2000/math/blob/b0c811d4b557db3c2e8bf26b20ba459a990f6cfd/research/fermat-mixed-rail-root-trie-exact-local-density.md). At a good discriminant prime on the cross-collision factor but not the same-scale factor, the displayed common root is in the residue field (M,a,b are units and a+b cannot vanish there). The collision is thus an actual retained root digit, not a conflict inferred from independent signs.

## Triple symmetry and the elliptic factors

For three consecutive scales recenter the middle one, so the square tests are F(s^(-1)x),F(x),F(sx). The three two-test quotient curves are elliptic (each is a double cover with four distinct branch points and a rational point at x=0), and the three-test double quotient
```
 C: y²=P(x)=F(s^(-1)x) F(x) F(sx)
```
has genus two. The full genus-five Jacobian is isogenous to the product of these four quotient Jacobians: the deck group is (Z/2)^3, and the pullbacks of the differential spaces for nonempty character subsets land in the corresponding character eigenspaces. The dimensions sum to five (the three one-test quotients have genus zero), so the sum map of these Jacobians is an isogeny. This argument also works for three mixed affine tests provided their branch sets stay disjoint, but the next symmetry requires a centered geometric progression.

The identity F(−1/x)=−F(x)/x² gives P(−1/x)=−P(x)/x^6. Over Q(i) the map
```
                 (x,y) -> (−1/x, i y/x³)
```
is a nonhyperelliptic involution. Put z=(x−i)/(x+i), Y=y/(x+i)^3. The involution becomes (z,Y)↦(−z,−Y), so Y²=G(z²) for a cubic G. Explicitly
```
 G(z²)= (1−z)^6 P(i(1+z)/(1−z))/(2i)^6.
```
The two elliptic quotients are Y²=G(u) and U²=uG(u), given by the two commuting nonhyperelliptic involutions with u=z². They are smooth because the original branch points are distinct and neither fixed x-value ±i is a branch point (none of the branch roots is nonreal). Their two differential lines are opposite under the involution and furnish an isogeny to the genus-two Jacobian. Complex conjugation exchanges the two involutions, hence the two factors; over Q this pair is their quadratic restriction-of-scalars isogeny factor. In particular the full comparison splits into **five elliptic factors over Q(i)**, with three already defined over Q.

At any good prime p≡3 mod4 the genus-two contribution to the first Frobenius trace is zero. This can be read without isogeny formalism: the nonzero residue values pair under x↦−1/x, and their quadratic characters cancel since χ(−1)=−1. The x=0 character +1 cancels the infinity character −1 from the leading coefficient −1. This loses no mixed affine obstruction: the [Ogg-11 triangle](https://github.com/eliottcassidy2000/math/blob/7abce1be1ca80467f505edc7b271113bf4dd0610/research/fermat-mixed-signed-rail-odd-root-triangle_20261215.md) has different root pairs and fails at 11², whereas for the centered triple at M=16, x≡0 mod 11 makes all values units and squares. Trace cancellation does not assert the vanishing of the other three factors.

Three archive links: [the actual Berggren orientation torsor](https://github.com/eliottcassidy2000/math/commit/4579a7f97cdd9c83a48fef912de78f41611bbbd4) already shows why a finite trace and a global point are different claims; [the signed phase comparison at 21](https://github.com/eliottcassidy2000/math/commit/ee1a6fd333995aaef8549d557e786a814d116545) keeps real CRT-sign choices; [the absolute-frame Witt precision test](https://github.com/eliottcassidy2000/math/commit/ad4b13e4d8ba923c86895203cf8a43a0fe467cce) illustrates the different cost of keeping compatible local tests in one marked frame.
