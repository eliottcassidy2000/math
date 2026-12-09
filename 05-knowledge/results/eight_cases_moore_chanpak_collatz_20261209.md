# Eight cases: chromatic packing bounds and a two-line Jacobian obstruction

2026-12-09. **PROVED:** any degree-57 Moore graph has chromatic number at least 9; consequently it is neither a plane unit-distance graph nor a distortion-bounded approximate one as quantified below. On 3,250 marked tournament cycles with triangle- and square-free disjointness, a plane unit-distance presentation has packing weight at most 361,009 if the plane is 6-colorable, and at most 369,149 if it is 7-colorable. **PROVED:** a global polynomial automorphism cannot interpolate the two shortcut Collatz branches as first coordinates on parallel lines, and a global first coordinate linear in the seed cannot do so even among Keller maps. **OPEN:** ordinary Chan–Pak completeness and Collatz. The eight cases do not give a proof of either from the established implications.

Inputs: [the exact marked Moore equivalence and the ordinary count distinction](moore_chanpak_inverse_20261129/NEIGHBORHOODS.md), [linear support/height bounds](moore_micro_macro_width_20261202/README.md), [the same-seed planar area chart](collatz_same_seed_area_unit_contacts_20261209.md), and [Keller collisions versus unit-contact hinges](chanpak_jacobian_unit_hinges_20261128/README.md). Use the two plane-color cases supplied in the question, consistent with the [five-color obstruction](https://github.com/openai/math/tree/main/preprints/The-Euclidean-plane-is-not-five-colorable-September-23-2026). The Jacobian assertion here is over \(\mathbb C\) in dimension **two**, not the now-refuted all-dimensions statement; compare [Gao's higher-dimensional results](https://arxiv.org/abs/2608.00222).

## 1. The case table, with actual statements and no independence claim

Use \(M\) for existence of the abstract degree-57 Moore graph and \(J\) for the planar Jacobian conjecture. A **plane presentation** below means a marked disjointness graph represented by actual unit-length edges in \(\mathbb R^2\); extra ambient contacts are harmless. A **two-line witness** means a polynomial map with constant nonzero Jacobian whose first-coordinate restrictions to the two parallel parity lines give the two Collatz formulas (Section 4). The table lists necessary consequences, not the assertion that all eight cases can actually occur.

| \(M\) | plane \(\chi\) | \(J\) | Abstract marked packing at 377,001 | Plane marked packing upper bound | Two-line Keller witness |
|---|---:|---|---|---:|---|
| yes | 6 | true | attained | 361,009 | impossible |
| yes | 6 | false | attained | 361,009 | would itself refute \(J\); not supplied |
| yes | 7 | true | attained | 369,149 | impossible |
| yes | 7 | false | attained | 369,149 | would itself refute \(J\); not supplied |
| no | 6 | true | not attained | 361,009 | impossible |
| no | 6 | false | not attained | 361,009 | would itself refute \(J\); not supplied |
| no | 7 | true | not attained | 369,149 | impossible |
| no | 7 | false | not attained | 369,149 | would itself refute \(J\); not supplied |

In all eight rows, the ansatz with the first coordinate linear in the seed throughout the plane fails. In all eight rows, 377,001 already occurs as an **ordinary** tournament Hamiltonian-path count by the inherited witness, independent of whether it occurs in the abstract marked family.

## 2. The saturated marked graph cannot come from plane contacts, even approximately

If \(G\) exists, its adjacency obeys \(A^2+A=56I+J\), so its nonprincipal eigenvalues are \(7,-8\). For an independent set \(S\), project its indicator off the constant vector and use the least eigenvalue \(-8\) to get \(|S|\le 3250\cdot8/(57+8)=400\). Thus eight colors can cover at most 3,200 vertices. This gives \(\chi(G)\ge9\) outright. The Moore packing equivalence identifies the **disjointness** graph at the marked maximum, so this bound concerns the correct graph, not its intersection complement. A graph homomorphism into a plane unit graph would pull back a seven-coloring to it; no such homomorphism exists. Injectivity was not needed. This uses just the seven-color upper bound, not the truth value of the lower alternative.

There is a uniform distance-distortion obstruction too. Color the cells of a regular hexagonal tiling of circumradius \(r\), assigning each boundary point to one of its cells. Centers lie on the triangular lattice of pitch \(\sqrt3\,r\); label them \((i,j)\) in a \(60^\circ\) basis and color by \(i+3j\bmod7\). The same-color sublattice has basis \((-3,1),(1,2)\); its basis norms in the unscaled triangular lattice are both \(\sqrt7\) with angle \(120^\circ\), and it has index seven. Two same-color points in different cells are separated by at least \((\sqrt{21}-2)r\), while two in one cell are at distance at most \(2r\). For a proposed realization whose edge lengths lie in \([a,b]\) with \(a>0\) and \(b/a<(\sqrt{21}-2)/2\), choose \(r\) so \([a,b]\subset(2r,(\sqrt{21}-2)r)\). The resulting seven-coloring forbids all such edges in one color. Thus a degree-57 Moore witness, if it exists, cannot have a plane realization in which the longest prescribed edge is less than about 1.291 times the shortest. This also obstructs a polynomial-coordinate workaround that still reports those measured lengths in the plane: applying the coordinate map and pulling back the coloring gives the same contradiction. It does not require a robust **six**-color version of Hadwiger–Nelson.

## 3. Quantitative marked packing caps using the 6 versus 7 split

Let \(D\) be the disjointness graph of 3,250 marked directed odd cycles, with no triangle or square as in the earlier Moore extremum. Its weighted marking polynomial at 2 is \(1+2(3250)+4|E(D)|\), because at most two marked cycles can be mutually disjoint. For any color class \(S\) of size \(a\) in a graph with these restrictions, let \(t=\sum_{v\in S}\deg(v)\). For each outside vertex \(x\) write \(d_S(x)=|N(x)\cap S|\). No pair of vertices in \(S\) has two common neighbors, so
\[
 \sum_{x\notin S}d_S(x)(d_S(x)-1)\le a(a-1).
\]
For any integer \(h\ge1\), the product \((d_S(x)-h)(d_S(x)-h-1)\) is nonnegative. Expanding and summing gives
\[
 t\le
 f(a):=\min\left(a(3250-a),\
             \min_{1\le h\le a}
              \left\lfloor\frac{a(a-1)+h(h+1)(3250-a)}{2h}\right\rfloor
          \right).
\]
Set \(f(0)=0\). The finite separable maximization
\(D_k(s)=\max_{0\le a\le s}(D_{k-1}(s-a)+f(a))\), initialized by \(D_0(0)=0,\ D_0(s>0)=-\infty\), bounds \(2|E|\) by \(D_k(3250)\). It does not optimize over real graphs, so the following numbers are upper bounds, not claims of attainable extrema.

| Colors \(k\) | Class-size relaxation \(D_k(3250)\) | \(|E|\) at most | Marked weight at most |
|---:|---:|---:|---:|
| 6 | 177,254 | 88,627 | 361,009 |
| 7 | 181,325 | 90,662 | 369,149 |

A short exact replay (integer quantities here are within the exact JavaScript safe-integer range):
~~~js
const N = 3250, f = Array(N + 1).fill(0);
for (let a = 1; a <= N; ++a) {
  f[a] = a * (N - a);
  for (let h = 1; h <= a; ++h)
    f[a] = Math.min(f[a], Math.floor((a*(a-1)+h*(h+1)*(N-a))/(2*h)));
}
let d = Array(N + 1).fill(-Infinity); d[0] = 0;
for (let k = 1; k <= 7; ++k) {
  let e = Array(N + 1).fill(-Infinity);
  for (let s = 0; s <= N; ++s)
    for (let a = 0; a <= s; ++a) e[s] = Math.max(e[s], d[s-a]+f[a]);
  d = e;
  if (k >= 6) console.log(k, d[N], 1+2*N+4*Math.floor(d[N]/2));
}
~~~

The cap translates to an actual marked tournament restriction through the packing formula, not merely a heuristic color comparison. It cannot exclude 377,001 in the unmarked spectrum: that count has already been realized via the explicit inherited witness. It also supplies no witnesses for the two open prime lanes in [THM-4094, the Chan–Pak reduction](../../01-canon/theorems/THM-4094-hamiltonian-matching-deficit-and-two-prime-lane-completeness.md). The old exclusions of 7 and 21 are unconditional; the constructive half of [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) remains open. The next useful move on this route would be a physical tournament construction for those lanes, not another geometric explanation of why one marked family misses a value.

## 4. The Jacobian case split: a genuine implication for a specified Collatz ansatz

The marked per-prefix affine automorphisms of the earlier Collatz note are piecewise charts. An attempted globalization would put even and odd integer seeds on the parallel lines \(y=0,1\), and demand
\[
 P(2m,0)=m,\qquad P(2m+1,1)=3m+2
\]
for every nonnegative \(m\). Polynomial interpolation on each line forces \(P(x,0)=x/2\), \(P(x,1)=(3x+1)/2\). No polynomial automorphism \(F=(P,Q)\) of \(\mathbb C^2\) has those line restrictions. In general if \(P(x,e)=a_ex+b_e\) for \(e=0,1\) with nonzero \(a_e\), the two image lines are graphs \(Y=h_e(X)\). They must be disjoint, hence \(h_1-h_0\) is a nonzero constant over \(\mathbb C\). Shear the target to subtract \(h_0(X)\) from \(Y\). The new second coordinate of the resulting automorphism is divisible by \(y\), since it vanishes on \(y=0\). It is an irreducible coordinate polynomial, so is just \(c y\). Constant nonzero Jacobian now forces \(\partial_x P\) constant, in particular \(a_0=a_1\). This contradicts the shortcut slopes.

Therefore \(J\) true rules out a Keller interpolation on these two complete lines; \(J\) false merely makes the category of counterexamples nonempty, not this particular interpolation. In fact if one tries the common global ansatz \(P(x,y)=a(y)x+b(y)\), a constant nonzero determinant already forces \(a\) constant unconditionally. To see this, in \(\mathbb C(y)[X]\) set
\[
 R(X,y)=Q((X-b(y))/a(y),y).
\]
The chain rule gives \(\partial_y R(X,y)=\det DF/a(y)\). Thus all nonconstant-in-\(X\) coefficients are constants; \(R(X,y)=H(X)+R_0(y)\). Back in the polynomial coordinates, \(Q-H(P)=R_0(y)\), so \(R_0\) is polynomial. Its derivative is a nonzero constant divided by \(a(y)\), which proves \(a\) constant. This is an ansatz no-go, not a planar Jacobian proof. It also shows why replacing a piecewise guarded Collatz transfer by one polynomial Keller map cannot serve as an automatic sign or termination certificate.

The actual route that remains on the Collatz side is the signed same-seed area inequality, with the parity guard and carry kept. A true or false answer to \(J\) does not, by any implication proved here, force that inequality. The eight cases therefore expose two concrete dead ends and one quantitative marked bound; they do not collapse to a proof of either unrestricted target.
