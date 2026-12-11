# Block-shell zero graphs are analytic, not arbitrary dyadic isometries

Continue [Euler's parity-grid matching bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797025889583249) for quadratic-parity Walsh repairs. On a fixed parity grid, the dyadic matching condition is necessary but not sufficient. There is a stronger all-order divisibility obstruction on the possible root graph.

Let \(w(k_1,\ldots,k_s)\) be a block-symmetric integer shell weight with the denominator condition on mixed Newton coefficients
\[
 2^{|\alpha|-2}\mid \Delta^\alpha w(0)\qquad(|\alpha|\ge2).
\]
This is the condition appearing after changing from the block-binomial basis to Walsh coordinates. Assume its prescribed parity flips when any one block weight increases by two. Work on a parity grid \(k=r+2t\) having at least two consecutive \(t\)-values in every variable considered (e.g. block lengths at least three). Interpret the finite array by its unique Newton polynomial of the corresponding coordinatewise degrees.

**Analytic root graph.** For each choice of the other \(s-1\) coordinates in \(\mathbb Z_2\), there is exactly one root in the final coordinate, of the form
\[
 t_s=\phi(t_1,\ldots,t_{s-1}),\qquad
 \phi(t)=\sum_\alpha d_\alpha\,2^{|\alpha|-1} t^\alpha \quad (|\alpha|\ge1),
\]
with a separately integral constant, \(d_\alpha\in\mathbb Z_2\), and each linear coefficient odd. In particular a root graph can be a strict subclass of a parity-compatible partial dyadic isometry.

To prove this, first note that shifting the initial index preserves the divisibility of mixed Newton coefficients: the translated difference is an integral combination of differences of at least that order. The step-two operator is \(2\Delta+\Delta^2\) in each variable. A product of \(j\ge2\) such operators yields ordinary differences of orders \(d\) between \(j\) and \(2j\), each with coefficient divisible by \(2^{2j-d}\). Hence the step-two Newton coefficients of total order \(j\) are divisible by \(2^{2j-2}\). Passing from the binomial monomials to ordinary monomials divides by factorials with total 2-adic valuation at most \(j-1\). Higher terms thus have all their ordinary coefficients divisible by \(2^{j-1}\), where \(j\) is their Newton order. In particular the coefficient of any ordinary term of degree \(i\ge2\) is divisible by \(2^{i-1}\). The linear coefficients are odd by the flip condition, since all the higher terms are even.

Equivalently \(F(X)=2w(r+X)\), where \(X=2t\) when read in the step-two polynomial, has integral coefficients in the rescaled variables and has all first derivatives odd on the even locus. More explicitly, if \(W(t)=w(r+2t)\), take \(F(X)=2 W(X/2)\). Holding \(X_1,\ldots,X_{s-1}\) even, the last coordinate has a unique even root, by Hensel's lemma: modulo two the last-coordinate derivative is one and \(F(0)\) is even. At \(X_1=\cdots=X_{s-1}=0\) the implicit root is even. Shift the last coordinate by this root and solve recursively in total degree for a formal series in \(X_1,\ldots,X_{s-1}\). The multiplier of each new coefficient is the unit last-coordinate derivative, so all coefficients are integral. Substituting the even \(X_i=2t_i\) converges and dividing the root by two gives the claimed formula. The linear coefficients are odd by the first-order equation.

## Explicit extra obstruction and a smaller search space

For two blocks, in one parity grid the root map satisfies
\[
 \Delta^j\phi(t)\equiv0 \pmod{2^{j-1}j!}\qquad (j\ge1).
\]
Indeed the \(j\)-th difference of an integer monomial is a multiple of \(j!\) and only degrees at least \(j\) contribute. Modulo 8 the root map is of the form \(A+Bt+Ct^2\), with \(B\) odd and \(C\) even: degrees at least four disappear, and the degree-three term is \(4\) times a multiple of \(t^3\equiv t\bmod2\). There are just 64 such maps in the analytic class (32 once the root parity is fixed), versus 128 arbitrary dyadic isometries. For example swapping 0 and 4 alone modulo 8 is an isometry and preserves the root parity, but cannot occur: the four permitted dyadic pairs \((0,4),(1,1),(2,2),(3,3)\) have a third difference of \(-4\), not divisible by 8.

More generally, modulo \(2^k\) only degrees at most \(k\) need appear and a degree-\(j\) coefficient needs at most \(k-j+1\) bits. For a two-block grid this gives at most \(2^{k(k+3)/2}\) analytic candidates (and one can divide out coinciding polynomial functions), instead of \(2^{2^k-1}\) unrestricted binary-tree automorphisms. The analytic condition is still a relaxation of the coupled Walsh conditions across different parity grids. This note does not claim new unrestricted rank-ten optima.
