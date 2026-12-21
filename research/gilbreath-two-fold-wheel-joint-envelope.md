# Exact two-fold envelope from a marked wheel interval

This extends the [aligned cap-and-patch certificate](https://github.com/eliottcassidy2000/math/blob/0ab662af1018a1806b35ed0534dac17abbc93e9a/research/gilbreath-wheel-forced-exception-patches-direct-seam-9322-height-bits.md). Keep the two interior indexed candidate sets until *after* testing the apex rather than boxing the three dependent half-gaps.

Given four marked ranks with fixed endpoint primes A,D, let X,Y be the rough candidates between them with the prescribed respective mod-4 endings. A compatible completion is any x in X, y in Y with x<y. Set a=(x-A)/2, b=(y-x)/2, c=(D-y)/2. Its two-fold height is

    ||a-b|-|b-c|| = min(|a-c|, |a+c-2b|)
                   = min(|x+y-A-D|, |D-A-3(y-x)|)/2.

Indeed, for real u,v the difference of absolute values in absolute value is min(|u-v|,|u+v|); take u=a-b, v=b-c. The two linear channels must be large on the **same** completion. Maximizing each channel independently can still overestimate the apex.

To test if the maximum is at least integer h, for each x choose signs s,t in {+1,-1} and intersect x<y with

    s(x+y-A-D) >= 2h,
    t(D-A-3(y-x)) >= 2h.

Each of the four intersections is a possibly empty integer interval in y. Look up whether it meets Y. This gives O(|X| log(2+|Y|)) per threshold, or O(|X|+|Y|) with sorted lists: every finite endpoint increases in x before rounding and taking min/max. Binary search then gives the exact envelope in O((|X|+|Y|) log(2+D-A)). The same test works at a deeper seam if X,Y really parameterize the compatible raw block that determines those three entries; independently boxed deeper entries do not meet that hypothesis.

## Two witnesses and finite census

At cutoff 7, the actual consecutive primes 107,109,113,127 have candidate 121 in addition to the marked primes. The compatible half-gap triples are (1,2,7), (1,6,3), (3,4,3). The two channel maxima are both 6, but the joint maximum is 4. At cutoff 11, the actual consecutive primes 167,173,179,181 have extra candidate 169: the only triples are (1,5,1) and (3,3,1). The coordinatewise interval fold permits height 4; the exact joint maximum is 2.

Census: sieve primes through 16,290,089. With zero-based prime indices take i>=25 and i+3 in range. For each A=p[i],D=p[i+3], form the rough list by removing multiples of all primes through 97; select X and Y using residues of p[i+1],p[i+2] mod 4. Enumerate ordered pairs x<y. Take min/max of each resulting a,b,c for the conventional interval-fold baseline. At every fold the interval is [max(0,l0-u1,l1-u0), max(u0-l1,u1-l0)]; round the final upper bound down to the apex parity fixed by the marked ends of the gaps. The independent-channel baseline is min(max |a-c|, max |a+c-2b|).

- 1,048,550 windows; 695,769 have multiple completions.
- The joint test strictly improves the parity-rounded interval upper bound in 538,579 windows, and improves the independent-channel baseline in 318,286.
- In 27,469 windows it certifies height at most 2 where the interval upper bound exceeds 2.
- A largest observed improvement is 57 to 21 at primes (6576883,6576931,6576967,6577013); the independent-channel baseline there is 43.

These counts assume two *named endpoint primes per window* and both internal ranks' mod-4 endings. They are not a new million-gap wall certificate. The useful next test is to deploy the exact joint predicate only on hot patch cones inside the **existing** indexed cap anchors, where it might buy a cap without installing all these endpoint reads.
