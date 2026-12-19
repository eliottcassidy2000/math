# The width-ten pinned-prime versus gap-moment frontier

At width ten, with a common endpoint, full comparison sheet and parities, and apices 1 and 3, the largest number of consecutive initial primes one can pin while matching gap moments 0 through m is exactly **8−m** for every 0≤m≤6. Order seven is impossible with the first two entries pinned. The upper bounds follow from the [moment parity and Vandermonde method](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md); the witnesses collectively fill the entire frontier.

Listed middle entries are placed after the indicated number of initial primes and before the common endpoint. The two rows then have different apices 1 and 3.

| m | Initial primes pinned | Middle A | Middle B | End |
|---:|---:|---|---|---:|
|0|8|41|43|47|
|1|7|41,61|43,59|107|
|2|6|59,71,101|61,67,103|107|
|3|5|59,89,167,199|61,83,173,197|233|
|4|4|41,61,199,241,311|43,53,211,233,313|317|
|5|3|11,89,107,337,349,463|13,79,127,317,359,461|467|
|6|2|43,61,521,619,1259,1307,1453|41,73,491,659,1229,1319,1451|1811|

Orders 3–6 use the pinned [third-order certificate](https://github.com/eliottcassidy2000/math/blob/fa8ec5421644d0db15e4f356a0c87de0687fb80e/research/riemann-gilbreath-third-moment-sharp-width-ten-all-prime.md), [orders 4–5](https://github.com/eliottcassidy2000/math/blob/092c506a783386fa902514f7be75f0c99dcafc1c/research/riemann-gilbreath-fourth-fifth-moment-width-ten-prime-aliases.md), and [order 6](https://github.com/eliottcassidy2000/math/blob/02c432b6966522b85cd2492f0512ae756a925ec5/research/littlewood-gilbreath-width-ten-prime-2-moments-four-through-six.md). Orders 0–2 are new witnesses here and the displayed endpoints are their **exact minima** for the maximal pinned prefixes. The minimum is attained by one pair at orders 0 and 1 and by two at order 2. The second order-2 pair replaces its middle by 71,83,101 versus 73,79,103 at the same endpoint.

For the bound, pinning k initial entries and the endpoint leaves 9−k interior changes. By summation by parts the m nonconstant gap moments give m power-moment equations with distinct positions; if k≥9−m, their Vandermonde matrix has full column rank. For a maximal pinned prefix there are m+1 free sites. Its moment kernel is rank one, generated over the integers by the length-(m+1) finite difference with endpoints 1 or −1. On a common sheet the apex changes by an integer multiple of the stencil amplitude. The amplitude is even by top parity, and since the apex difference is two it must be ±2. Thus the endpoint minimization is exhaustive: orient the first middle change to +2, append the corresponding shifted digits, and test every prime endpoint through the witness. This compares just 5, 59, and 81 distinct ordered-prefix/endpoint candidates for m=0,1,2, respectively. All triangle signs, parities, and primality were checked exactly; signs can be tested with three-valued comparisons, not just a binary weak order.

This is the [atlas's fixed-moment versus marked data distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) and the [known-span exact pin budget](https://github.com/eliottcassidy2000/math/blob/77973fc289d3972aea1882971f1c7ba37bf62080/research/gauss-gilbreath-known-span-exact-pin-budget.md) made sharp simultaneously. Every witness skips primes after its common initial prefix. No consecutive-prime alias or Rule 30 result is claimed.
