# A compact rule for the Witt carry that escapes the head blocks

The [first-stage head-block obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/23736199b16d89807f538761b0ef74b3bcf82aa4/notes/project11-first-stage-frobenius-residue-blocks-and-carry-obstruction.md) shows that the first Witt addition carry has separation rank p−1. Thus a bounded list of separated products cannot encode it. There is nonetheless a compact uniform operation, and the additive identity it must satisfy determines it (up to one normalization).

Work over a field of characteristic p. Let F(x,y) be a symmetric homogeneous polynomial of degree d≥2 with F(x,0)=F(0,y)=0. Require the ordinary additive cocycle identity
```
F(x,y)+F(x+y,z)=F(y,z)+F(x,y+z).
```
The space of such F has dimension **one** at each d. In degree d=p^a, a≥1, its generator is the Frobenius pullback
```
C_p(x^(p^(a−1)), y^(p^(a−1))),
C_p(x,y) = [ x^p + y^p − (x+y)^p ] / p     (divide over Z before reduction).
```
In every other degree its generator is x^d+y^d−(x+y)^d (with its coefficients reduced mod p). In particular the first carry is exactly the unique degree-p symmetric normalized cocycle with coefficient of x^(p−1)y equal to −1. Neither arbitrary choices of the residual sectors nor a choice of order of additions is needed.

## Proof by one directional derivative

Write g(u)=∂_2F(u,0)=c·u^(d−1). Differentiate the cocycle in z and set z=0:
```
∂_y F(x,y) = c[(x+y)^(d−1) − y^(d−1)].
```
If p does not divide d, the ordinary coboundary has this derivative after scaling and has a nonzero x^(d−1)y coefficient. Subtract the appropriate multiple. A polynomial with zero y derivative has only powers of y divisible by p, and symmetry gives the same in x. This forces it to vanish when p∤d.

If d=p, the divided integral coboundary has exactly the shown derivative with c=−1. All its mixed exponents lie in 1,…,p−1, so termwise integration determines them uniquely, including the normalization. If p divides d and d>p, the coefficient of x^(d−p)y^(p−1) on the right is c times binom(d−1,p−1), a unit coefficient mod p before multiplying by c. Indeed the low digit of d−1 is p−1, or equivalently the binomial is congruent to 1 by its first p−1 factors. Such a y exponent cannot occur in an actual derivative in characteristic p. Hence c=0. Symmetry then forces F(x,y)=G(x^p,y^p), and the cocycle identity, symmetry and normalization descend to G by injectivity of polynomial substitution. Divide d by p repeatedly. Degree p is the exceptional terminal case; otherwise d eventually becomes a degree ≥2 prime to p, where the ordinary coboundary applies. The stated generators are nonzero and satisfy the cocycle identity by direct cancellation.

## Why this matters to the reconstruction

The degree-p carry can be computed by taking the degree-p ordinary coboundary over Z, dividing once by p, then reducing. On a long sum, the normalized carries of successive binary additions add to (Σ_i x_i^p−(Σ_i x_i)^p)/p, by telescoping; any binary parenthesization yields the same polynomial. The first [Witt relation-space input](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/efefbbd2a8412928ebe6e649964f1e05a4f5bcb9/Integration/Vanishing.lean#L147-L163) therefore has a named operation to add to the finite head templates, even though the expanded support grows with p. This is a law for **pure-head ordinary additive cocycles**. It does not claim that the third and later Witt coordinate formulas are ordinary additive cocycles in the head variables: lower slots must be retained there. It also gives no coefficient height for the source's reduced charts. The next source test is whether the lowered evaluation of the fresh polynomial factors through this one operation when the relation is x+y, or needs lower-coordinate information already when two first carries interact.

Archive bridge: [Collatz carry cocycle](https://github.com/eliottcassidy2000/math/blob/f0b6e24d1f82a38b04b1bf2391e37aaa1e1a79/01-canon/theorems/THM-4604-collatz-words-are-the-reducible-locus-carries-are-the-extension-cocycle-and-traces-only-hear-the-tuning.md) likewise uses the extension law to mark information a trace drops; its arithmetic states and obstruction are different.
