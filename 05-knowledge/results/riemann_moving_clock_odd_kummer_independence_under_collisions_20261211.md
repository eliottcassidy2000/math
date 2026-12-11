# The quadratic graph gives all eventual obstructions for moving translated clocks

The [signed-graph test](riemann_moving_translated_clock_collision_parity_graph_20261211.md) classifies the quadratic shadow. The odd-order filters introduce **no further permanent obstruction**, even when moving translations collide at branch points. The argument uses sheet involutions in place of private branch points.

Fix p odd and s<p distinct shifts B in F_p, with prescribed carrier eps_b and half-order h_b=(p-eps_b)/2. Let r be the rank of the quadratic mark equations (primitive inputs nonsquare, specified discriminants, and nonsquare torus elements when h_b is even). If those equations are inconsistent, the full-order count is zero. Otherwise the number of nondegenerate x with every x+b primitive and all translated clock phases of order h_b is

    p · 2^(-r) · rho(p-1)^s · product_(b in B) rho(h_b)
      + O(s sqrt(p) · 2^(s omega_odd(p-1)+sum_b omega_odd(h_b))),

where rho(n)=product over odd primes l dividing n of (1-1/l), and omega_odd counts those primes. The implied constant is absolute. In particular for fixed s and all sufficiently large p, **all** consistent moving banks and carrier requests have a witness. The formula does not claim every small prime works.

## The discriminants retain independent involutions

Work first over an algebraic closure of F_p. For z_b=x+b put D_b=-2 z_b^2-1 and N_b=z_b^2+1. The square classes of the D_b are independent. If j^2=-1/2 and j is not in F_p, the two roots -b±j have no collision with any other D row. If j lies in F_p, the roots of all possible translates give the edges of a single cycle on F_p, stepping by 2j. Any proper subset of its edges is a forest. Square classes record the parity incidence vectors of these edges, and forests have independent edge vectors. The restriction s<p is needed here.

Let K be the geometric multiquadratic field of **all** marked quadratic functions. Independent discriminant classes imply that for each b a deck automorphism of K flips sqrt(D_b) and fixes every other sqrt(D_c); the additional square-root marks may also change, which does not matter. In K write w_b=(z_b^2+sqrt(D_b))/(z_b^2+1). The involution inverts w_b, fixes all the other w_c, and fixes the rational inputs z_c.

## Odd Kummer independence without private places

For an odd prime l different from p, suppose a product of powers of the w_b and z_b is an lth power in K. Divide that relation by its image under the involution for b. The result is w_b raised to twice its marked exponent. Over a root z_b=i with i^2=-1, one sheet has a simple pole of w_b before further quadratic extension (the numerator is -2 and the denominator has a simple zero); the other has a simple zero by inversion. Further ramification only multiplies that valuation by a power of two. It is therefore prime to l. Since twice the exponent times that valuation must be divisible by l, the exponent of w_b vanishes modulo l. Repeat for all b. The remaining z_b exponents separately vanish modulo l by their distinct roots and the same power-of-two ramification argument. This proves geometric independence for each odd l, regardless of any collisions among torus and input places.

## Descent, fibers, and counting

When the quadratic signs are consistent, choose r independent polynomial-square-class rows. Adjoin roots of their polynomials multiplied by constants of the prescribed signs. The base cover over F_p is geometrically connected of degree 2^r, and over every admissible x its rational fiber has either 2^r points (all signs match) or zero. A discriminant root is represented on it after scaling by a constant of the corresponding square class. For a split carrier w_b is a function into the multiplicative group; for a nonsplit carrier multiply the scaled root by the square root of the nonsquare constant in F_(p^2) to define w_b in the norm-one torus. Frobenius in the constants sends the function to its inverse, precisely the norm-one descent.

For odd squarefree d_b|h_b and k_b|(p-1), pull back the degree-d_b power map in the appropriate torus at w_b, and the degree-k_b multiplicative power map at z_b. Over the algebraic closure these are the [Kummer covers](https://stacks.math.columbia.edu/tag/09I6) just proved independent, prime by prime. The combined cover is geometrically connected of degree L=2^r product_b d_b k_b. It is tame by construction; only the at most 5s roots of the translated polynomials and infinity contribute branch points. Riemann–Hurwitz gives genus O(sL). Over each acceptable x the rational fiber has L points if the selected power conditions all hold, and zero otherwise. Inverting a chosen w_b does not change those tests. The [Hasse–Weil curve bound](https://www.math.colostate.edu/~pries/Preprints/00DecPreprints/05VIGRE.pdf) divided by L gives p/L+O(s sqrt(p)); removing the bad fibers costs O(s) after division.

The odd part of maximal half-order for w_b^2 is equivalent to excluding each odd-prime power subgroup for w_b; the quadratic marks already impose the entire two-primary condition. The corresponding input statement is identical. Signed Möbius sums over the d_b,k_b produce the displayed formula. For fixed s the main term is p^(1-o(1)) and the error p^(1/2+o(1)), uniformly in the moving bank. This does not require the original branch sets to stay apart, and does not identify the torus theories with an absolute shtuka.

Replay: 3,192 moving-bank/carrier jobs through p=397, with 583,044 input trials and explicit injected collisions. The discriminant rank was full in every job; direct field exponentiation found 289 simultaneous full-order inputs, none in the 341 quadratically inconsistent jobs.
