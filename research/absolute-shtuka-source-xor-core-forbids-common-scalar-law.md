# An actual source XOR core has no common scalar score law

**Conditional consequence of the pinned source axioms:** if the stipulated source object exists, its join-of-columns ranks cannot admit a single classical scalar-score representation on all admissible paths. This does not contradict the axioms, which do not assert such a representation. It does show that the obstruction is forced in the actual path vocabulary, not just in a synthetic Gaussian flag example.

## Four named paths on two binary coordinates

Take I to be two coordinates of the source's Boolean test object. On the four local states let X,Y,Z be the two bits and their XOR. Use [M64137 lines 63–87](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M64137.lean#L63-L87) to form three paths F(ker X), F(ker Y), F(ker Z), using F here for the *input path constructor* (bottom for t≤0, specified partition for 0<t≤1, top afterward). The fourth path W uses the kernel of the entire two-bit address, namely w253013 I. All four are admissible with support I; each of the three single-bit paths admits a singleton support after the appropriate local permutation.

Let a=log 2. In the entropy coordinate h of [w536605, w538031, w401833](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M64137.lean#L51-L96), each single-bit path is the indicator of 0<h≤a, up to integration-null endpoints. Indeed each of its positive middle classes has two of the four states. The fourth path is the indicator of 0<h≤2a, since its middle classes are singletons. Consequently the singleton variance parameters are a and the W variance parameter is 2a.

## Which pair tests really apply

For any single-bit path and W, their two adjusted partition chains are comparable in the precise sense of w882850: they consist of the address kernel, one intermediate partition, and top, with W only using the endpoints. The source's [w159699 / v827334.normal](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M17294.lean#L41-L58) therefore reports the centered Gaussian pair with covariance a, by the entropy overlap integral.

For any two distinct single-bit observables, the ordered pair is itself an invertible linear address of the two-bit states. Relabel by that local permutation, leaving every other coordinate fixed; it qualifies under [Renaming](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M64137.lean#L35-L47). Now their paths use two disjoint singleton supports. The source product and the normal marginal law give independent centered Gaussian pair tails. The source's move field transports these reports back to the *original* pair of paths: use singleton columns for the individual dimensions and row [1,1] for the join, then recover the meet by modularity. This step needs invariance of dimension of the join only, not an equivariance claim about the abstract submodules.

## The covariance contradiction

Any shared ordinary scalar law preserving these ranks would preserve all one- and two-dimensional tail probabilities, since a rank-one row reads OR and the individual columns read the marginal tails. In the order X,Y,Z,W the covariance matrix would have to be
```
a · [ 1  0  0  1
      0  1  0  1
      0  0  1  1
      1  1  1  2 ].
```
Its Schur complement is −a. Equivalently the variance of W−X−Y−Z would be −a. This is impossible. Every input pair has a valid Gaussian law in its own marked chart; those charts cannot be glued to one classical scalar sample, even before asking for arithmetic height or Frobenius constraints.

There is also a sharp repair threshold for retaining the three single-bit laws and their exact pair independence: if their three covariances with W stay at a, then Var(W) must rise from the source value 2a to at least 3a, attained in the scalar model W=X+Y+Z. If Var(W)=2a stays fixed, the three covariances must have squared sum at most 2a², so the greatest common nonnegative covariance is a√(2/3). These are scalar repair costs, not changes proposed to the source.

Thus one cannot finish the absolute-shtuka dictionary by making every support-connected core split. A correct dictionary has to represent the source's rank geometry without assuming a single scalar state for the four named paths. The proof does not establish or refute existence of the asserted absolute object.
