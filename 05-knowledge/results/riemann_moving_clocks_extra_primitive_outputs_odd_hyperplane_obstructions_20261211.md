# Extra primitive outputs can create genuine odd obstructions in moving clock banks

The [moving-input theorem](riemann_moving_clock_odd_kummer_independence_under_collisions_20261211.md) says that primitive translated inputs and maximal clocks have no eventual obstruction beyond the quadratic signed graph. This changes if we also request arbitrary squarefree polynomial outputs to be primitive. The complete extra test is a finite list of odd-field hyperplane avoidance problems. A seven-output bank exhibits an exact cubic obstruction even when its quadratic marks and clocks are consistent.

## Criterion

Use s distinct translated clocks with carriers eps_b and half-orders h_b, and m nonconstant squarefree polynomial reads F_i in F_p[x] of bounded degrees; include the translated inputs among the reads. Remove every zero or pole excluded by either bank. Let r be the square-class rank of the quadratic requests, including chi(F_i)=-1, the prescribed clock discriminants, and the norm sign for each clock with h_b even. If these signs are inconsistent, the count is zero.

Factor F_i = c_i product_j P_j^(A_ij) with monic irreducible P_j and A_ij in {0,1}. For each odd l dividing p-1, choose a fixed generator of F_p^times and let a_i be the discrete logarithm of c_i modulo l. Define

    beta_l = Prob_{z uniform in F_l^J}[(A z)_i+a_i != 0 for all i].

If any beta_l is zero, no input works: the l-power symbols of the actual P_j(x) are one assignment of z. A test is only needed for l<=m, since larger l give beta_l>=1-m/l>0. If the tests pass, the full number of inputs is

    p · 2^(-r) · (product_(odd l|p-1) beta_l) · product_b rho(h_b)
      + O_(s,m,degrees)(sqrt(p) · 2^(m omega_odd(p-1)+sum_b omega_odd(h_b))),

where rho(n)=product_(odd l|n)(1-1/l). Consequently for fixed bank sizes and degree bounds these are all the eventual obstructions, uniformly over polynomial coefficients, shifts and carriers: finitely many small positive beta values are bounded below by constants, while the larger ones have product p^(-o(1)). This is a moving-input and moving-output theorem, not an Artin claim for fixed integers.

## Why the hyperplane coefficient is exact

In the primitive-root inclusion–exclusion, pick any subset of the bad l-power tests on rational outputs. These give affine equations on the factor symbols, with either no solution or codimension r_l over F_l. Select a basis of the associated factor-row space. Its products of monic factors have independent Kummer classes over the geometric multiquadratic field: a nonzero row product has some root with valuation nonzero mod l, and the ramification in the quadratic field multiplies the valuation by a power of two. The constants prescribe twists for the basis equations; consistency makes every other twist follow. At a chosen clock the corresponding sheet involution inverts its w_b, fixes the other w's, and fixes *every* rational polynomial. Thus the same odd-prime division argument as for translated inputs separates the clock subgroup tests from the rational row space, even when polynomial roots hit the clock places.

The combined tame cover has degree 2^r times the selected independent odd Kummer degrees. Its number of branch places is bounded in terms of the bank sizes and degrees, and its rational fibers above qualifying inputs have the full degree. Apply the same Riemann–Hurwitz and Hasse–Weil estimate as in the moving-input proof, normalizing by the degree so that each consistent intersection contributes its exact main-term weight with O_(s,m,degrees)(sqrt(p)) error. For the rational part this weight at l is l^(-r_l), exactly the probability for the affine intersection. Inclusion–exclusion now gives beta_l, and the independent clock tests give rho(h_b). The argument does not count any inconsistent intersections as geometrically connected covers.

## A three-factor bank that fails exactly at the cubic gate

Take distinct linear polynomials U,V,W, for example x,x+1,x+2. Take a generator g and set c=g^(odd part of p-1), so c is nonsquare but is an l-power for every odd l|p-1. Ask all seven reads

    U, V, W, cUV, cUW, cVW, UVW

to be primitive. At the quadratic level each nonsquare assignment to U,V,W makes all seven nonsquare. It is compatible with three translated clock requests on x,x+1,x+2 at all sufficiently large p, since the other relevant branch places are disjoint outside finitely many primes.

At an odd l, all seven subset sums of the three factor labels must be nonzero. For l=3 the pair tests force the three nonzero labels equal, and then the triple sum vanishes. In fact the exact number of admissible label triples over F_l is

    (l-1)(l-3)^2.

Start from (l-1)^3 nonzero triples. The three opposite-pair events have sizes (l-1)^2, their pair intersections have size l-1, and their triple intersection is empty. The zero-total event with all entries nonzero has size (l-1)(l-2) and misses all opposite-pair events. Subtraction gives the formula. Thus asymptotically the whole bank with these clocks works in the p=5 mod 6 progression and is impossible for every p=1 mod 6. Unlike using duplicate scaled copies, all seven valuation rows here are distinct, and the cubic obstruction comes from a real dependence across marks.

Replay: 201,716 finite label assignments through l=41 checked the exact formula. For the 37 primes p=1 mod 6 below 400, 6,863 input trials gave 857 simultaneous quadratic passes and no simultaneous noncube output bank (even without imposing clock constraints).
