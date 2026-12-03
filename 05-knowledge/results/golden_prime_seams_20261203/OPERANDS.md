# The two partners at one integer

## From the operation fibres to a Fibonacci-prime test

Fix an output integer \(n\). A marked summand \(x\) has partner \(S_n(x)=n-x\). A marked divisor \(x\) has partner \(M_n(x)=n/x\). The repository keeps the operands together in [THM-2422, operation fibres and twin-center ancestry](../../../01-canon/theorems/THM-2422-operation-fibres-summand-closure-and-twin-center-ancestry.md). Its [divisibility shadow](../session259_arithmetic_graph_growth_20261111/multiplicand/RESEARCH.md) forgets the partner. Here both involutions act on the rational projective line; their integral domains can be retained separately when a walk is meant to use positive integer operands.

**PROVED.** Put \(T_n=S_n\circ M_n\). For every \(n\ge5\), composing twice at output \(n\) is conjugate over the rationals to composing once at output \((n-2)^2\). The change of address is particularly simple:
\[
  T_n(x)=n-n/x,\quad h_n(x)=(n-2)(x-1),\qquad
  h_n T_n^2=T_{(n-2)^2} h_n .
\]
Indeed \(T_n^2(x)=n-1-1/(x-1)\), as an identity on the projective line. In the intermediate chart \(z=x-1\), the two-step map is \(z\mapsto n-2-1/z\), represented by the determinant-one matrix with rows \((n-2,-1),(1,0)\). The trace is exactly \(n-2\). Thus 5 doubles to 9, and 9 doubles to 49. The eigenvalue ratio of the one-step matrix at 5 is \(u=(3+\sqrt5)/2=\varphi^2\), up to inversion. At 9 it is \(u^2\). Their traces as quadratic units are 3 and 7. At \(n=5,x=2\) the factor partner is \(5/2\), so this conjugacy needs the rational projective line. A path in the integral graph requires a divisibility and positivity check at every edge.

**PROVED.** For every prime \(p\equiv1\pmod5\), put \(k=(p-1)/5\). Then
\[
 p\mid F_k\quad\Longleftrightarrow\quad T_5^k=1\text{ in }\mathrm{PGL}_2(\mathbb F_p)
 \quad\Longleftrightarrow\quad T_9^k=1\text{ in }\mathrm{PGL}_2(\mathbb F_p).
\]
Here 5 is a nonzero square modulo \(p\) by quadratic reciprocity. The two roots \(\varphi,\psi\) of \(X^2-X-1\) are distinct and their ratio is \(-u\). The index \(k\) is even, so Binet's formula identifies \(F_k=0\) with \(u^k=1\). The matrix for \(T_5\) has trace 5 and determinant 5, hence eigenvalue ratio \(u\) or its inverse. This proves the first equivalence. Since \((u^k)^5=1\), squaring that ratio kills no nonidentity fifth root. The conjugacy proves the second equivalence. The same observation applies to split nonscalar \(T_n\) under doubling wherever its determinants and the change of address are units and its eigenlines distinct.

There is a physical five-address model over each of these prime fields. The split torus fixing the two eigenlines individually has order \(p-1\), hence a unique order-five subgroup. Take its orbit on address 0. This orbit has five points because 0 is not an eigenline. The transformation \(T_5^k\) restricts to the identity or a five-cycle there. Choosing a generator of the subgroup orients its orbit as the regular tournament with steps 1 and 2. Both possible prime actions are automorphisms of that tournament. The fixed-point count minus one is exactly the required \(+4\) or \(-1\), independent of the choice of generator. Apply \(h_5\) to transport the pointed orbit to output 9. This map and the identity test use arithmetic at a single prime.

**FINITE-EXACT.** At 11, iterating \(T_5^2\) gives \(0,5,1,\infty,4,0\). At 211, \(T_5^{42}\) fixes every address. On their five-point orbits the marks give −1 and +4. The full test at both nodes agrees with independent Fibonacci doubling on all 306 eligible primes through 10,000 (60 zeros). Formulae for the associated Hecke sum and its oscillation appear in [the analytic proof](PRIME.md).

## Negative Collatz and the half-lattice

Negation sends the usual odd Collatz numerator \(3x+1\) on negative inputs to \(3m-1\) on positive magnitudes, with all subsequent divisions by 2 preserved. The golden map at node 5 takes \(z\) to \((3z-1)/z\). On homogeneous coordinates it updates \((b,a)\) to \((3b-a,b)\) and preserves \(b^2-3ab+a^2\); its fixed-point equation is \(u^2=3u-1\). On input \((m,1)\) its first numerator is the negative-Collatz numerator. Its next step retains the preceding coordinate. For example the accelerated negative Collatz cycle on magnitudes reads \(5\mapsto7\mapsto5\), with valuations one and two. The golden update on \((5,1)\) gives \((14,5)\) and then \((37,14)\). That second coordinate tells exactly where the two recursions diverge.

In the [half-lattice triangle construction](../chanpak_49_443_half_lattice_angular_rails_20261203/README.md), integer legs of opposite parity have integer hypotenuse whenever the latter lies in the half-lattice. An odd quarter cannot be an integer square sum. Allowing one strict half-integer leg allows a strict half-integer hypotenuse. A transversal with gap one is
\[
  (a,b,c)=\left(m,(m^2-1)/2,(m^2+1)/2\right),\quad
 (a/c,b/c)=\left(2m/(m^2+1),(m^2-1)/(m^2+1)\right).
\]
Every positive half-lattice right triangle with integral marked leg \(a=m\) and \(c-b=1\) occurs, since \((c-b)(c+b)=m^2\). Thus the sine and cosine are rational, and the denominators of the lengths divide two. The three cases are \((7,24,25),(8,63/2,65/2),(9,40,41)\). The odd member \(m=15\) gives \((15,112,113)\). Normalizing twice a primitive integer triple gives the separate gap-one-half family in the cited result.

The role of \(\{7,8,9\}\) depends on the observable. Their two-step partner matrices have traces 5, 6, 7. Their ordinary tournament classes and their five-cycle-marked subsets are counted in [the five-site construction](FIVE.md). In the [square-sum arrival calculation, §5](../session132_fractran_tournament_recursion_20261031/prime_graphs/PROOFS.md), 41, 43 and 47 share these three arrival roots despite lying in different prime groups. In the [principal modular-curve atlas](../modular_789_bridge_20261116/README.md) the three levels have genera 3, 5, 10. The consecutive Euclid parameters 7 and 8 give the triple (15,112,113), while the pair 8 and 9 gives (17,144,145). These are explicit examples of why the marked transition and the underlying arithmetic input matter.

Reproduce the finite checks with `python3 -B -O verify_operands.py`.
