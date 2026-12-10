# Minimum rational marked charts with an actual 7-adic readout

[Euler's 834-slot optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1796877767767839) gives the abstract rational partial multiplication table. Impose, as in the [golden compatible-chart result](harmonic_golden_compatible_group_chart_minima_20261210.md), the extra requirement that the whole actual local reduction factor through the same finite quotient. For \(U=\mathbb Z[1/30]^\times\) and \(E=\{x\in U:1-x\in U\}\), require injectivity on \(E\), all its product decisions, and a compatible quotient \(U\to(\mathbb Z/7^k)^\times\).

| Required \(k\) | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| Exact minimum group size | 966 | 1134 | 1764 | 4116 | 14406 |
| Distinct minimum kernels | 1 | 3 | 5 | 4 | 1 |
| Size of local unit group alone | 6 | 42 | 294 | 2058 | 14406 |

For \(k\ge5\) the minimum is exactly the size of the local unit group \(6\cdot7^{k-1}\). At depth 3 no cyclic chart is possible at the optimum: the imposed local parity splits off a factor of order two, while the other factor has even size. This is an example where the best abstract chart is cyclic but the best chart compatible with one particular local transport is not.

## Proof and replay

Use exponent coordinates \((s,x,y,z)\) for \((-1)^s2^x3^y5^z\). Form forbidden vectors by taking distinct marked label differences \(u/v\) and false products \(uv/w\) with \(uv\notin E\), as in Euler's census. Group by valuation and store a sign mask. Negating the valuation triple preserves each forbidden sign. Store only triples with \(z>0\), or \(z=0,y>0\), or \(z=y=0,x\ge0\). This gives 2075 nonzero valuation triples and one pure-sign triple. In particular vectors on the first axis are forbidden at both signs precisely for \(1\le x\le14\) on that half-axis.

A valid kernel has Hermite projection
\[
(a,0,0),\ (b,d,0),\ (c,e,f),\qquad
0\le b,c<a,\quad 0\le e<d,\quad a,d,f>0.
\]
The three kernel lifts have signs \(u,v,w\), and the group order is \(2adf\). There is no lost target-group generality because the image of the unit group is abelian and the sign must survive by \(2,-2\in E\).

Use base 3 discrete logs modulo \(7^k\). It is a generator, since its order modulo 7 is 6 and \(3^6-1\) has 7-adic valuation one. If \(L=3\cdot7^{k-1}\), and \((A,B,C)\) are the logs of \(2,3,5\), the local kernel conditions are
\[
Aa+Lu=0,\quad
Ab+Bd+Lv=0,\quad Ac+Be+Cf+Lw=0\pmod{2L},
\]
where the first equation is simply \(Aa+Lu=0\). Equivalently require \(a=0\bmod L\), \(b=-A^{-1}Bd\bmod L\), \(c=-A^{-1}(Be+Cf)\bmod L\), then assign the three signs by dividing the respective integer log sums by \(L\) and reducing modulo two. The inverse exists because 2 has order \(L\) modulo \(7^k\): its order modulo 7 is 3 and \(2^3-1=7\). The log pairs for the first three rows \((A,C)\) are \((2,5),(26,29),(194,29)\); always \(B=1\).

Search \(D=adf\) in increasing order over multiples of \(L\), starting at the larger of \(L\) and 417 by the unconstrained bound. For every factorization enumerate \(b,c,e\) in the indicated ranges and residue classes. A forbidden valuation \((x,y,z)\) lies in the projection exactly when
\[
k_3=z/f,\quad k_2=(y-k_3e)/d,\quad k_1=(x-k_2b-k_3c)/a
\]
are all integers. In that case test the mask at \(k_1u+k_2v+k_3w\bmod2\). The following transcript gives the winners as \((a,b,c,d,e,f;u,v,w)\).

~~~text
7:
  (483,424,41,1,0,1;0,1,1)
49:
  (63,36,10,9,5,1;0,1,0)
  (567,109,158,1,0,1;0,1,1)
  (567,298,347,1,0,1;0,1,1)
343:
  (441,197,137,2,0,1;0,0,1)
  (441,197,15,2,1,1;0,0,0)
  (882,319,137,1,0,1;0,1,1)
  (882,319,578,1,0,1;0,1,1)
  (882,613,284,1,0,1;0,1,1)
2401:
  (1029,197,725,2,0,1;0,0,1)
  (1029,197,309,2,1,1;0,0,0)
  (2058,1642,725,1,0,1;0,1,1)
  (2058,1642,1754,1,0,1;0,1,1)
16807:
  (7203,4729,1754,1,0,1;0,1,1)
~~~

The finite input is the same [Slilaty 99-element catalogue](https://combinatorialpress.com/jcmcc-articles/volume-124/the-p-smooth-and-p-golden-partial-fields/) as the [ternary-depth replay](harmonic_bypass_exact_ternary_depth_and_golden_reduction_20261210.md). One can accelerate the census by bounding the three valuation coordinates by \((21,12,9)\), iterating triples in the candidate lattice within that box, and looking up their signs; test the slice \(z=0\) once before iterating \(c\). The order computation above only uses exact integer residue arithmetic.

Reducing the compatibility character modulo two gives \(s+y+z\), since the base 3 log of 2 is even and those of 3 and 5 are odd. All allowable kernels are contained in this parity kernel, so their target splits as \(C_2\times(\mathbb Z^3/\Lambda)\). At depth 3 the second factor has order 882, proving the noncyclic assertion. Separately, for actual reduction the maximum 7-adic valuation among rational label differences is two, and among false product differences it is four. These follow by taking the valuations of the cleared numerators from the same 99 fractions (the distinct stripped numerators for the latter with valuation four are just \(2401\), stripping factors 2, 3, 5). Therefore depth 5 and beyond already give exact local charts, and they are minimal by local surjectivity.

## Retrofitting the 834-slot chart is strictly dearer

For the particular 834-slot optimum \(417s+x-198y-267z\), the maximum possible common quotient with \(C_{6\cdot7^{k-1}}\) has order dividing 6. Modulo 2 the two maps differ (\(s+x+z\) versus \(s+y+z\)), and modulo 3 the valuation rows \((1,0,0)\) and \((2,1,2)\) are not proportional. Hence the joint image is the full product at all depths. Keeping that fixed optimum and adding mod 7 costs 5004 slots, whereas designing the two requirements together costs 966.
