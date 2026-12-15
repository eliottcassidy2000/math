# One allowed inactive block removes the half-prime spill cutoff

In the balanced rank-two terminal transpose model, let f be a prescribed first-layer degree-j binary form of weighted-power rank ρ, and let every other leading layer be zero. Put c=p−j, δ=(j−1)ρ, Q=cρ, A=(p−1)ρ. The exact unrestricted cost in layers 2 through D is
```
(D−2)A+Q
```
under the single condition **δ≤p−j**, for 2≤D≤b and 2≤j≤p−2. This removes the extra 2δ≤p hypothesis of the [empty-block proof](https://github.com/eliottcassidy2000/math/blob/931ba9a8eaea4dc561d08c701a4c652f519ba46d/research/scalar-angular-unrestricted-joint-spill-wider-all-depth-no-gain.md). It uses its block formula and induction, but counts empty directions after allowing one bad block rather than requiring all inactive directions to stay empty a priori.

## The two inequalities that replace the half-prime bound

We need only consider 2δ>p, since the earlier proof handles the rest. Then δ≤c implies j<p/2, hence j≤p−3. Also
```
Q+2δ = ρ(p+j−2) ≤ (p−j)(p+j−2)/(j−1) < p².
```
In the induction's backward sweep the cost bound on an individual layer is still s_d≤Q+2δ−1. Each full inactive p-child block costs p beyond Q, so there is room for **at most one** such block, and never for an entire p²-block. A polynomial of degree at most j≤p−3 is determined even after dropping one more of the inactive directions.

## Induction with the extra empty-direction loss

Attainment and the base D=2 are unchanged. Suppose there is a lift with total below (D−2)A+Q and the smaller prefix bound already holds. Then s_D≤Q+δ−1 and there are exactly ρ active reciprocal parents at depth D−1, since another would cost c≥δ. Projection shows there is exactly one active path per active root at every earlier depth. For all nonterminal layers this means that top input is zero at the first possible digit on each inactive output parent's children: every child of such a parent has zero top aggregate mod p.

At the terminal layer there is no room for even one full inactive block, because δ<p. The lower part on output parents has the form B+p^(D−2) F_(D−1)(w_(b−1)), with B constant on parent siblings. The p−1 inactive directions under any given grandparent are zero mod p^(D−1); after division this is polynomial interpolation. It forces that entire lower part to vanish there, including on the possible active direction, and makes the depth-(D−2) aggregates of w_(b−1) divisible by p. As in the original proof, D=3 follows: the resulting projective correction at layer 2 cannot be supported solely on the ρ active roots (a nonzero word needs c+1>ρ). An inactive root with such a correction costs p beyond Q.

For D≥4 start the backwards sweep with d=D−1. The term from w_(b−1) is already divisible by p^(d−1). Any lower remainder that is not divisible by p^(d−1) would fill an entire p²-block of output labels, forbidden by the new inequality. Divide the whole lower correction by p^(d−1) and reduce mod p. On each depth-(d−2) grandparent it is a degree-≤j polynomial in the p child directions. There is at most one active direction per grandparent, and globally at most one inactive direction could have nonzero polynomial value, because it would fill its p-child block beyond Q. Thus each polynomial has at least p−2 roots, more than j. It vanishes identically. This proves s_d≥A and makes the w_(b−1) aggregates at depth D−3 divisible by p², by reading the leading coefficient.

That p² divisibility projects to all earlier levels. Thus for d≤D−2 the w_(b−1) contribution vanishes mod p^d. On each depth-(d−2) grandparent the remaining lower term is constant; if nonzero mod p^d, it would fill at least p−1 *inactive* p-child blocks there, impossible when at most one is allowed. Hence s_d≥A there as well. At layer 2 there is no further lower term. For the running bounds, at d≥3 subtract the known later nonterminal costs ≥A, the terminal lower bound Q, and the inductive bound on the prefix through d−1 from the assumed total to obtain s_d≤Q+2δ−1. At layer 2 the resulting bound is s₂≤A−1, which is stronger. This completes the contradiction. All line interpolations use the original marked coordinates, not Fourier flags.

## First new cubic example

For f=X²Y over F₁₁, ρ=3, δ=6 and p−j=8, so the old half-prime inequality fails but the new criterion applies. Its exact cost through depth five is 114, attained by (30,30,30,24). A sum of just two independent cubes is squarefree over the algebraic closure in characteristic 11, while X²Y has a double root; the three-cube polarization identity gives rank at most three. The step is analogous to the [rooted probe budget](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb): the invariant is how many independent local reads remain after a loss, not whether every nominal read is present. This is still a scalar support theorem, not a projective Lean lift.
