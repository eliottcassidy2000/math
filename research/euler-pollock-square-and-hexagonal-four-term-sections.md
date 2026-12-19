# Square and hexagonal norm sections of one five-term Pollock chart

Combine the [Pythagorean hinge](../05-knowledge/results/pollock_hadwiger_pythagorean_hinge_20261129/README.md) with the [square and triangular sections of FCC and BCC](./euler-voronoi-companion-geometric-symmetry-and-petersen-rank-four.md). The latter are sections of the site lattices of the rhombic dodecahedron and truncated octahedron. The lattice geometries below are realized as quadratic forms on the same four-term chart; neither solid is being identified with its section.

Use shifted tetrahedral indices and F(v)=(v³−v)/6. Take the four indices
```
m+z+x+y, m+z−x−y, m−z+x−y, m−z−x+y.
```
Their sum of tetrahedral values, with a free fifth F(t), is
```
4F(m)+F(t)+2m(x²+y²+z²)+4zxy.
```
This follows by applying the pair-reflection identity separately to the two pairs at centers m+z and m−z. The exact strict-positivity tests are |x+y|≤m+z−2 and |x−y|≤m−z−2, with t≥2.

* **Square section z=0:** the residual divided by 2m is Q=x²+y². The positive chamber is |x|+|y|≤m−2. The Pythagorean pair (3,4) and axis (5,0) are the same shell, with both charts positive for m≥9.
* **Triangular/hexagonal section m=2h, z=h:** the residual after subtracting 4F(2h)+F(t)+4h³ and dividing by 4h is Q=x²+xy+y². The two positivity fences are |x+y|≤3h−2 and |x−y|≤h−2. The actual pair centers are h and 3h, not equal centers. In (u,v)=(x+y,x−y) this is the integral form (3u²+v²)/4 with the mark u≡v mod 2. Thus the solid's triangular section gives a genuine split-center positive Pollock family, not just a new parity projection.

## Exact positive lift of a hexagonal orbit

Send an integral Q-representation by the dihedral symmetry of the hexagonal lattice into x≥y≥0. On this sector u=x+y≥v=x−y≥0. The absolute differences |x−y| among its dihedral copies are v, x+2y, 2x+y. The copies with difference v have |x+y|=u. Therefore a copy is positive iff the representative in this sector satisfies *both* fences. In fact if v>h−2 none can pass the narrow fence; if v≤h−2 but u>3h−2, then x+2y=(3u−v)/2>h−2, so a rotated copy cannot rescue the failed wide fence. This is an exact orbit-by-orbit test, not a claim about all orbits on a given norm shell.

In particular every represented Q in [0,(h−2)²] lifts to five strictly positive summands when h≥2 and t≥2, since v≤sqrt(Q) and u≤2sqrt(Q/3). The leading constant 1 of this universal Q window cannot be enlarged: at Q=4^j the form has only the six axis choices obtained by scaling the unit representations. Indeed x²+xy+y² even forces x and y even, so divide by four repeatedly. Those axes require h≥2^j+2. Take h=2^j+1 to fail at Q=(h−1)².

## A common Pythagorean shell and a contrasting one

The labels 5 and 13 reveal a real square/hex distinction. Q=25 has the square (3,4) offset, but the hex chart has only axis choices: x²+xy+y²=0 modulo five forces x=y=0 modulo five (the discriminant −3 is a nonsquare there). In contrast Q=169 has (5,12) on the square chart and (8,7) on the hex chart, besides the common axis (13,0). The hex pair satisfies u=15,v=1, so it is positive already at h=6, whereas the axis needs h=15. For example, the four indices are (33,3,7,5) at h=6. Adding any fifth t≥2 gives an exact positive tetrahedral sum. The two charts have different baselines: the equality asserted here is of the normalized norm targets, not of raw integer sums across the charts.

This combines the useful features of the two sections: the square chart allows Pythagorean trades, and the split chart uses a differently shaped positive region and a different arithmetic norm filter. The global target still requires picking a center and fifth summand for the desired exact integer. Neither Pollock's five-term conjecture nor another open conjecture is proved by the orbit test.