# Width eight: twelve indispensable arms cost 59,850

The exact unrestricted first-hit height at twelve arms is **59,850**, at prime **61**, with the unique minimizing list

    (19,52,388,523,682,803,817,1207,1279,1363,1480,1496).

The stem is again C=10, K=40, F=210. This is the tenth minimizing family on that stem across arities 8–12. The twelve-arm witness was separately tested against all primes through 113, including all single-arm deletions; the full family's obstructing primes were 61. The mode is alternating for t=1 mod 3 and full for t=2 mod 3.

To replay the exhaustive lower bound use `global(12,65000,"any")` from the [eight-to-eleven replay](https://github.com/eliottcassidy2000/math/blob/4e0a4b6dd3c456f52fd7eaba6def5dd5cdf3f9b9/research/gilbreath-width8-both-first-hits-eight-to-eleven.md). Expected output: `[59850,[[61,10,40,[19,52,388,523,682,803,817,1207,1279,1363,1480,1496]]]]`. The maximum physical gap is 10+40·1496. Every single deletion restores admissibility. This does not realize a consecutive-prime tape.
