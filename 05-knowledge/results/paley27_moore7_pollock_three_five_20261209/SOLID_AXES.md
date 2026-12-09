# The solid-number axis: five cubic stencils and their exact ternary budgets

## What the geometric 3→5 says, and does not say

For a regular Schläfli chart \(\{p,r\}\), the angle condition compares \((p-2)(r-2)\) with 4. Equality gives the three Euclidean regular tilings (triangular, square, hexagonal); strict inequality gives the five spherical Platonic charts. Duality reverses \((p,r)\). Thus their orbit sizes are \(1+2\) in the flat case and \(1+2+2\) on the sphere. This is not a causal implication from degree-seven Moore graphs. Rather, [the affine Moore result](README.md) gives a second exact rigidity calculation: a two-regular cyclic fiber must split into pentagon and pentagram, yielding a cubic Petersen panel after adding the incidence matching. The degree-two Moore ladder has all odd cycles as the diameter varies, but at diameter two its member is the pentagon. Degree three at diameter two is the Petersen graph. The two mechanisms can be compared without confusing graph degree, simplex dimension, and face size.

## A triangular layer changes degree without changing the marked index

Write \(T_n=\binom{n+2}{3}\), the tetrahedral sequence; a triangular layer is \(\binom{n+1}{2}\). The ordinary s-gonal sequence is \(P_s(n)=\binom{n+1}{2}+(s-3)\binom n2\), so its pyramid is \(T_n+(s-3)T_{n-1}\). Varying s is a polygonal choice, while summing in n increases simplex dimension. These two actions are not interchangeable in the basis of shifted simplices.

For the five Platonic number families the full cubic stencils on \((T_n,T_{n-1},T_{n-2})\) are:
\[
\begin{array}{c|c|c|c}
\text{solid}&\text{polynomial}&\text{stencil}&
\text{minimum local budget, all }3^r\\\hline
\text{tetrahedron}& n(n+1)(n+2)/6 &(1,0,0)&1\\
\text{cube}&n^3&(1,4,1)&4\\
\text{octahedron}&n(2n^2+1)/3&(1,2,1)&1\\
\text{icosahedron}&n(5n^2-5n+2)/2&(1,8,6)&2\\
\text{dodecahedron}&n(9n^2-9n+2)/2&(1,16,10)&1
\end{array}
\]
Here “budget” is the number of positive-index terms that suffices to realize all residues modulo every power of three, not a bound for exact positive integer sums. The stencil comes by polynomial identity. For octahedra there is also literal dissection: \(O_n=n^2+2\sum_{j<n}j^2\); split each square into its two triangular layers and sum. In the cube, order three coordinates and break ties by fixed label priority. Each of the six permutations contributes a shifted simplex with shift its number of descents; the distribution is \(1,4,1\). In particular dual solids need not have the same arithmetic stencil or the same budget.

## Exact proof of the ternary budget

- Tetrahedron and octahedron: on each fixed residue \(n_0\bmod3\), the chart \(u\mapsto C(n_0+3u)\) is bijective modulo every \(3^r\). For example \(O(n+3h)-O(n)=h[(6n^2+1)+18nh+18h^2]\). For \(T\), it is \(h[3n^2+6n+2+9(n+1)h+9h^2]/2\). The brackets divided by the stated unit are units mod 3, so the maps are exact 3-adic isometries in the hidden coordinate. This is why reducing the index from 81 to 27 before asking for a value mod 27 would lose a digit: a class modulo 27 lifts across the three possible next digits of the value.
- Dodecahedron: its polynomial is \(n+(9/2)n^2(n-1)\). The difference quotient for any pair of inputs is 1 mod 3, hence the whole map is already bijective modulo all \(3^r\), with no marked extra input digit.
- Cube: its mod-9 image is \(0,\pm1\), so three terms miss \(\pm4\). Four signed units/zeros suffice mod 9, and one can always choose a nonzero unit term (for residue zero use \(1+(-1)\)). A unit cube fills its entire residue class mod 9: on each unit index class modulo 3 the difference of cubes has valuation \(v_3(n-m)+1\), proving bijectivity after dividing out the fixed 9 in that chart. Thus four terms lift to all higher powers.
- Icosahedron: mod 3 the image is \(\{0,1\}\); the smooth input classes 0 and 1 lift bijectively to those value classes since the derivative mod 3 is \(n+1\). Pick two smooth inputs to realize any prescribed target: \(0+0,1+0,1+1\) at the first digit, with the remaining digits set in one of the smooth inputs. One term cannot give 2 mod 3.

One more distinction lives inside the icosahedral exceptional chart. There is a unique \(\zeta\equiv2\bmod3\) with \(I'(\zeta)=0\), because \(I''(\zeta)=15\zeta-5\) is a unit. With \(h=n-\zeta\in3\mathbb Z_3\) and \(A=I''(\zeta)/2\),
\[
 I(n)-I(\zeta)=A h^2\left(1+\frac{5h}{2A}\right).
\]
The bracket has a unique 3-adic square root congruent to one. Multiplying h by that square root is a bijective isometry on \(3\mathbb Z_3\) (on each additional digit its linear coefficient is 1). Thus the singular chart is exactly a square fold, while the other two are smooth. This is a concrete case where a singular branch can be skipped for additive selection but cannot be ignored in reconstructing the original chart.

The [prior simultaneous Pollock completions](../pollock_moore_solid_axes_20261209/README.md) supply a different, absolute-height control over certain prime-scale windows. The present ternary budgets settle only the local selection at 3; a proof of the classical global budgets needs a uniform argument in the integers and cannot be inferred from Moore closure, the five stencils, or the local table.
