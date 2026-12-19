# Exact rotation labels on a Pythagorean shell

Extend [Shannon's prime lock](./shannon-pollock-finite-pythagorean-bank-prime-lock.md) in the square section of the [Pollock norm chart](./euler-pollock-square-and-hexagonal-four-term-sections.md). The two endpoints are already supplied. This labels their connecting move, not a method to find a point of a prescribed norm.

Let z=x+iy and z'=x'+iy' be primitive integer pairs with common squared norm N. Every odd prime p dividing N splits into two Gaussian primes: an inert prime would divide both coordinates. At each split prime exactly one of its two Gaussian factors divides each endpoint, with multiplicity v_p(N); otherwise the pair would not be primitive. At 2 each endpoint has the same exponent, at most one, of 1+i.

The unique orientation-preserving plane rotation z↦z' is multiplication by z'/z. Its least positive integer denominator is the product of p^v_p(N) over the odd p where the endpoints choose opposite Gaussian factors. Matching Gaussian factors cancel. At a changed prime, clearing the remaining Gaussian denominator with an ordinary integer requires the full p-power, and that power suffices. The assertion follows from Gaussian unique factorization.

In particular the direct turn from (3,4) to (4,3) is (24−7i)/25 and really needs denominator 25, not 5. Without primitivity, direct division instead gives the universally valid expression N/gcd(N,xx'+yy',xy'−yx'); for example the moved pair in (4,26,0)→(4,10,24) can be reduced by a common 2 and requires only denominator 13. On the equal-center square section these turns preserve the four-term Pollock contribution whenever both named endpoints pass the positivity test. Split centers need not preserve the height under such a turn. No global coverage assertion follows.
