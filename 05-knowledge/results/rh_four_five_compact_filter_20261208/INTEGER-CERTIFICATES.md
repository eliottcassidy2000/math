# A square-clock version with exact integer comparisons

In the [compact filter](README.md), one can use clocks 16=4² and 25=5², with matching dilation r=25/16. Their log ratio is the same irrational number, so neither the spectral proof nor the L-shaped boundary count changes. For fixed N this is again an RH-equivalent eventual sign test when N is large enough under RH, and eventual positivity for any fixed N implies RH.

The advantage is arithmetic, not a better dilation: every chart scale c=16^i25^j is a rational square, so c^(-3/2) and every merged coefficient are rational. All outgoing knots X=p/c are rational. Every A(cX) is then a finite sum with rational coefficients times log primes. After a positive common denominator is cleared, the sign check is exactly a comparison of two **integers**, products of powers of distinct primes. Thus neither floating-point log rounding nor an unresolved branch near zero is needed for a finite boundary check.

This is a constructive certificate at a specified prime knot. It gives no finite bound beyond which every knot has the same sign, so it does not convert RH to a finite search.
