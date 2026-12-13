# A knight chart for the staircase and two literal square-sum ports

This extends the [colored route forest](https://github.com/eliottcassidy2000/math/commit/727671182a41e72afeacbe570b2cc897fadf676f), the [square-sum 23 theta port](https://github.com/eliottcassidy2000/math/commit/b48e206685681520793d4981b81e33ef6c83332d), and earlier [Gaussian Pythagorean axes in square-sum graphs](https://github.com/eliottcassidy2000/math/commit/198a149cb967f52974515a79797a2f215c66a50b). These are exact geometric dictionaries, not proofs that the prime boundary holds.

## Induced knight chart and the two boundary hits

Use endpoint coordinates (u,v)=(i,i+t). Send them to
```
(x,y)=(u+2v, 2u−v).
```
The two coordinate steps become the orthogonal equal-length knight offsets (1,2) and (2,−1). The image consists exactly of y≡2x mod 5, since the inverse is u=(x+2y)/5, v=(2x−y)/5. Of all eight signed knight offsets only the two chosen axes and their negatives preserve this congruence. Thus this is an **induced** square grid inside the infinite knight graph, not just a drawing whose unused knight edges might corrupt the witness forest. Along actual backward witnesses only the appropriate directed halves of these axes are used. The remaining four offsets leave the marked coset. A knight tour can use all eight; it is not the same object as the acyclic staircase.

In this chart the signed clearance of i≥c t is
```
i−ct = ((1−c)x+(2+3c)y)/5.
```
The unit boundary is horizontal (y=0), and the triple boundary is 11y=2x. The two marked cells (21,7) and (24,8) become (77,14) and (88,16): neighboring lattice sites on that boundary line, separated by (11,2). The 3, 2, 11 reading is literal in this chosen chart. Both routes nevertheless end at the same actual half-gap 7, from 113 to 127; their clearance coordinates do not identify the route or its toll.

In Gaussian coordinates the knight directions are the signed swaps of (1,2), the eight-point orbit of 1+2i. Squaring gives −3+4i of norm 25. This is exactly the primitive 3–4–5 triangle: the sign/swap chamber is retained before squaring, which otherwise identifies antipodal parameters.

## One Euclid column explains the two other triangles

The plotted labels give 21=3·7 and 24=3·8. The primitive Pythagorean triples (15,8,17) and (7,24,25) arise from the **same** Euclid column m=4 by choosing n=1 and n=3. In that column the even leg is 8n, while the odd leg and hypotenuse sum to 32; changing n transfers 8 from the odd leg to the hypotenuse while tripling the even leg. This is a structural connection among 7, 8, 15, 17 and 24, not an identification of the orange cells with triangles in a square-sum graph.

For a primitive triple a=m²−n², b=2mn, c=m²+n², the edge b–c always exists in the square-sum graph because b+c=(m+n)². The edge a–c never does, since a+c=2m² is nonsquare. Thus the (15,8,17) carrier supplies 8–17 already in Q17; the (7,24,25) carrier supplies 24–25 in Q25, *not* in Q24. On the fixed square-25 register, complements are instead 15↔10, 16↔9, 17↔8, 23↔2, 24↔1, and 21↔4 versus 7↔18. These complements explain why the route ledger must retain the literal port, not just the sum 25. The new vertex 24 has contacts 1 and 12 in Q24, and the archived Q23→Q24 failure is not contradicted by the later 24–25 port.

For completeness the remaining possible edge a–b admits an exact parameter criterion. It is present iff there are coprime positive u,v with v odd and
```
n=2uv,   m=2u²+v²−2uv > n.
```
Indeed if a+b=s² then (m+n)²−s²=2n². Both m+n and s are odd, so r=(m+n−s)/2 and h=(m+n+s)/2 are positive, of opposite parity, with rh=n²/2 and gcd(r,h)=1. The gcd divides m+n and n and hence is one. Thus the odd factor is v² and the even factor 2u². Conversely those coprime factors recover the square s² and guarantee coprime m,n of opposite parity. Neither n=1 nor n=3 permits this optional port. The smaller structural lesson is that a Pythagorean record has one forced port, one forbidden port and one conditional port; replacing them by one color erases the difference needed during gluing.
