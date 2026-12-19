# Erdős #367: no rational direct degree-24 ninth-power chart

Continue the [seventh-power degree-18 obstruction](https://github.com/eliottcassidy2000/math/commit/12ac00217d9d2de3e78cb13659180babf25691e3), separately from the [verified quintic Pell identity](https://github.com/google-deepmind/formal-conjectures/blob/052e41081fc7cd924311c33dbde51b56b2d6dd40/FormalConjectures/ErdosProblems/367.lean#L112-L136). The same two-quadratic ansatz also fails at threshold nine. For exponent 9/8, the direct minimal degree would be 24 with ninth-power ports of combined degree 27. Here we test **degree 24**, not a general degree obstruction. The dehomogenized chart is
    Q(t)^9 S(t) / U(t)^12 = 1 + O(t^(−9)),
with monic quadratics Q,U, a monic sextic S and nonconstant quotient. It has no model over Q₃.

Translate U to t²−D and write Q=t²+A t+B, v=B+D. The coefficients at x^7 and x^8 in (1−D x²)^12 /(1+A x+B x²)^9 must vanish, because the polynomial part fixes S. When A=0 the x^8 coefficient is 495 v^4; this forces Q=U and the quotient constant. Otherwise scale t by A and normalize A=1. Dividing the two coefficients by 99 yields
    P = -65+182v-130v²+20v³+(-26+20v)D,
    Q = 130-455v+455v²-130v³+5v⁴+(91-130v+30v²)D+5D².
The expansion uses binomial coefficients in the formal power series, without assigning real branches. Write P=b+aD and Q=e+cD+5D². Without dividing by a, eliminate D by forming 5b²−abc+a²e. The necessary polynomial is
    -44785+207532v-390780v²+384800v³-211120v⁴+62400v⁵-8000v⁶.
Its leading coefficient −8000 is a 3-adic unit, so any Q₃ root has v₃(v)≥0, and at each of v=0,1,2 modulo three it returns 2. There is no Q₃ root.

This rules out only the stated minimal-degree chart with Q and U both quadratic, and the second ninth-power port homogenizing at infinity. It leaves higher-degree, different allocation, and non-Pell constructions available. It is not an upper bound for the original problem.
