# One interior tap buys distance if its coefficient is tied across translates

Euler's vertex theorem lets each nonzero incidence coefficient vary independently. That theorem does not carry over to convolution, where each tap has one coefficient reused at every translate. In fact, throughout every perfect field of characteristic $p$, the four-tap stencil
\[
F=a+bX^{2p}+cY^{2p}+dXY^{p-1},
\qquad a,b,c,d\ne0,
\]
has **exact convolution distance four** for every choice of the four global coefficients. The tap polytope has only three vertices. In binary this is simply $1+X^4+Y^4+XY$.

Suppose a Laurent multiple has weight at most three. The [Newton polygon of a product](https://www.math.clemson.edu/~sgao/papers/polytope_irr.pdf) is the Minkowski sum: the exposed face for any linear functional comes from the product of the two exposed face polynomials, which is nonzero. In particular every edge normal of $F$ also gives an edge of a multiple. A multiple cannot have weight below three, and if it has exactly three then it is a triangle whose three edges have precisely those normals. Removing an overall monomial, it must have the form
\[
G=A+BX^N+CY^N,\qquad A,B,C\ne0.
\]
Removing that monomial does not alter divisibility by $F$, since $F$ has no coordinate factors.

The stencil is squarefree: $\partial F/\partial X=dY^{p-1}$ and $F$ is coprime to $Y$. If $p\mid N$, perfectness makes $G$ a $p$th power, and squarefreeness lets us take its root without losing divisibility by $F$. Repeat until $p\nmid N$.

Now the Euler derivation $E=X\partial_X+Y\partial_Y$ kills $F$: all four monomials have total degree divisible by $p$. Hence $F\mid E(G)$. But $E(G)=N(G-A)$, and $F\mid G$ would imply $F\mid A$, a contradiction. Thus weight three is impossible. Weight four is attained by the stencil itself.

So it is exactly the shared coefficient system that buys the extra cancellation obstruction. With independent nonzero coefficients at every incidence, the same four positions guarantee only three. With one global coefficient per tap, all four choices continue to contribute distance, even in small characteristic and at arbitrary ranks.
