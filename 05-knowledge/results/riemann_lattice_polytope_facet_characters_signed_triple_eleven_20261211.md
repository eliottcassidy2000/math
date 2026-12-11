# A facet filter for lattice characters, and an exact eleven-clock from two signed triples

2026-12-11. The checkerboard correction on rational boards is one member of a finite-character boundary law. The proof below works in any dimension and distinguishes a signed residue count from the matching defect it can only bound. For the two archived triples, keeping their first and third slots gives a concrete test in which two different sides can share a Fourier mode at 11 but cannot share one at 5.

## Facet filter

Let K be a bounded, full-dimensional polytope in R^d, d≥2, with primitive integral outward facet normals a_F, support intercepts h_F, and normalized facet volumes V_F (Euclidean facet volume divided by covolume of ker(a_F)∩Z^d). Let χ:Z^d→C* be a nontrivial finite character, and write Δχ(S)=Σ_(x∈S∩Z^d) χ(x). Say F is resonant when χ is trivial on ker(a_F)∩Z^d. For a resonant F there is a unique ζ_F≠1 with χ(x)=ζ_F^(a_F·x), by primitivity. Then for R≥1, and any bounded translation s,

    Δχ(RK+s) =
      R^(d−1) Σ_(F resonant) V_F ζ_F^(L_F+1)/(ζ_F−1)
      + O_(K,χ)(R^(d−2)),
    L_F = floor(R h_F+a_F·s).

The same law holds for a board eroded by a fixed finite step set A containing 0. Use L_F=floor(Rh_F+a_F·s)−max_(v∈A) a_F·v; keep the original V_F. The erosion is the board of points x such that x+v belongs for every v∈A. Rational *normals* suffice; the h_F need not be rational.

Proof. Choose e∈Z^d with χ(e)≠1, and multiply the sum by 1−χ(e) to get Σ_x χ(x)(1_P(x)−1_P(x−e)), where P denotes the board. The contributing points lie in bounded-width strips at facets. Intersections of strips at distinct facets contain O(R^(d−2)) lattice points (opposite parallel strips are disjoint for large R). Up to that error the strip of F with k=a_F·e>0 consists, with negative sign, of slices a_F·x=L_F+1,…,L_F+k; with k<0 it consists with positive sign of L_F+k+1,…,L_F. A slice within O(1) of RF contains R^(d−1)V_F+O(R^(d−2)) lattice points, by counting tangent-lattice fundamental cells: only boundary cells are ambiguous, and their total volume is O(R^(d−2)). Bounded displacements of its edge planes change the slice by the same order. This also handles erosion, since all its intercepts move by O(1) at fixed R.

In a nonresonant slice, translate by a fixed tangent lattice vector t with χ(t)≠1. The symmetric difference is confined to its boundary cells, so its χ-sum is O(R^(d−2)). In a resonant slice of level j, χ=ζ_F^j. Here ζ_F^k=χ(e)≠1, and the signed geometric sum over the slices, divided by 1−χ(e), is ζ_F^(L_F+1)/(ζ_F−1), for either sign of k. This proves the formula.

For a prime p and χ(x)=exp(2πi b·x/p), a facet survives exactly when [a_F]=[b] in projective space over F_p. For the checkerboard in dimension two, this is exactly the two-odd-components condition, and the coefficient reduces to (V_F/2)(−1)^L_F. This extends the signed-count ingredient in the [symmetric polygon calculation](https://github.com/eliottcassidy2000/math/commit/79e1640e0a1cbc24024cef9c584c3aaf9472ec73) and the [general polygon matching bounds](https://github.com/eliottcassidy2000/math/commit/03ccee37b9c4bc6c98b1ef565caf49e97a089a39), not the matching theorem. For broader lattice-sum context see [Berline–Vergne's local Euler–Maclaurin formula](https://arxiv.org/abs/math/0507256); the strip argument gives this specific character coefficient directly.

## The marked pair (2,−5,3), (−1,5,−7)

Delete the marked middle slot (the entries −5 and +5). On the remaining square chart take a=(2,3), b=(−1,−7) as normals. The determinant is −11. Therefore modulo every prime except 11 their normal lines are distinct, including at both 3 and 5. Modulo 11, b=5a. This is a projective identification at 11, not an identification of the two characters themselves or a level-11 elliptic correspondence.

On the parallelogram |a·x|≤R, |b·x|≤R, with integral R, take χ(x)=ζ^(a·x), ζ=exp(2πi/11). Set u=a·x, v=b·x. The map Z²→Z² has image exactly v≡5u (mod 11), since the image is contained in, and has the same index as, this congruence lattice. If n_j counts integers in [−R,R] of residue j mod 11, the χ-weighted sum is exactly

    Σ_(j mod 11) ζ^j n_j n_(5j).

For R≡5 (mod 11) the n_j are all equal, so the sum is zero exactly, despite all four facets being resonant. For R=11s, n_0=2s+1 and all other n_j=2s, so the sum is exactly 4s+1. The two infinite progressions demonstrate that resonance selects eligible facets but does not guarantee a surviving boundary term. Each of the four edges of K has normalized length 2/11. For a general R the facet formula thus predicts (2R/11)[D_R(ζ)+D_R(ζ^9)]+O(1), with D_R(z)=Σ_(j=−R)^R z^j; both progressions give the expected linear term. At 3 or 5 any nontrivial character sees at most one opposite facet pair.

A checkerboard analogue with identical continuum widths is the standard integral-radius diamond and its translate by (1/2,0). The first has signed count (−1)^R(2R+1); in the translate the two x-support phases oppose, and reflection x↦1−x pairs the entire lattice board into opposite colors, giving zero exactly. Thus removing phase loses information even after all facet normals, widths and edge lengths are fixed. This is the same reason to retain a mark and its image separately in the projective dictionary; it does not provide global Frobenius glue.

Replay (JavaScript; integer congruences, no complex tolerances). The inverse has numerators 7u+3v and −u−2v over 11.

```js
const mod=(x,n)=>(x%n+n)%n;
for(let R=0;R<=160;R++){
  const actual=Array(11).fill(0), deck=Array(11).fill(0);
  for(let u=-R;u<=R;u++){
    ++deck[mod(u,11)];
    for(let v=-R;v<=R;v++){
      if(mod(7*u+3*v,11)||mod(u+2*v,11))continue;
      ++actual[mod(u,11)];
    }
  }
  for(let r=0;r<11;r++){
    if(actual[r]!==deck[r]*deck[mod(5*r,11)])throw Error("fiber");
    if(R%11===5&&actual[r]!==actual[0])throw Error("zero");
  }
  if(R%11===0 && actual[0]-actual[1]!==4*R/11+1)throw Error("amplitude");
}
```

## One erosion destroys every exact leading cancellation phase

For the same board, erode by 0, ±(1,0), ±(0,1). Its exact half-widths in (u,v) are U=R−3 and V=R−7. The order-11 coefficient at scale R is again the sum of the two interval transforms, now D_U(ζ)+D_V(ζ^9), times 2/11. Unlike the original coefficient, it never vanishes in any of the eleven phases, for any primitive ζ.

Indeed, write the two residue count vectors as a constant plus their excess vectors, and pull the second excess vector back by j↦5j. The polynomial whose coefficients are the sum of these two excess vectors vanishes at a primitive eleventh root exactly when the coefficients are all equal: the minimal polynomial is 1+z+…+z^10. Its total coefficient sum modulo 11 is (2U+1)+(2V+1)=4R−18. Hence vanishing could occur only at R≡10 (mod 11). There, U≡7 and V≡3, so the first excess set is {4,5,6,7}, and the second pulled-back excess set is {0,2,4,5,6,7,9}. The coefficient at 4 is two, while at 1 it is zero. Thus there is no cancellation even in the only candidate phase. In particular every primitive order-11 character on the shared normal line has magnitude comparable to R after the first erosion, uniformly in integer R→∞. Without erosion it had an infinite exact zero progression.

## Full Manhattan erosion clock: eleven depth classes, three bounded phases

After k Manhattan erosions the exact half-widths are U=R−3k and V=R−7k. Suppose R≥7k. For fixed k and R→∞ the table below lists *all* residue classes in which the coefficient of R vanishes, for any primitive eleventh root on the common normal line. It also gives the exact surviving sum there, independent of the root.

| Depth | Radius phase | Exact sum on that phase |
| --- | --- | --- |
| k=11m | R≡5 (mod 11) | 0 |
| k=11m+3 | R≡9 (mod 11) | −8m−3 |
| k=11m+8 | R≡1 (mod 11) | 8m+5 |

All other pairs of depth and radius residues have a nonzero leading coefficient (at fixed depth). A linear cancellation can therefore be restored at depth three, but return to an exact zero first occurs at depth eleven.

Proof. For S≥0, let E_S be the set of residues that have one extra representative in [−S,S], above the common floor of (2S+1)/11. This set is invariant under negation and depends only on S mod 11. As before, a leading cancellation requires that 1_(E_U)+1_(5^−1 E_V) have all eleven entries equal, so 4R−20k+2≡0, or R≡5k+5. At this phase, the residues u=U mod 11 and v=V mod 11 sum to ten. If u=v=5 both excess sets are empty. Otherwise E_u and E_v are complementary: for u<5, E_u consists of −u,…,u, and the residues occurring twice in [−(10−u),10−u] are precisely those outside E_u. Thus it remains to ask whether E_u is invariant under multiplication by five. Since E_u is also invariant under negation, and −1 and 5 generate the full multiplicative group modulo 11, the only possible E_u are empty, {0}, or all nonzero residues (the whole set is too large to be an excess set). These occur at u=5,0,10. Substituting u≡2k+5 gives k≡0,3,8 respectively.

For the exact sum, write n^(U)_j=A+1_(E_U)(j) and n^(V)_j=B+1_(E_V)(j). If both excess sets are empty the product is constant. If the first set is {0} and the second is its complement, the product at 0 exceeds the product elsewhere by B−A=−(8k+9)/11. When the sets reverse, the product difference is A−B=(8k−9)/11. Summing against any primitive character gives exactly those differences, which yields the table. The congruences and exact sums were independently replayed for all radius phases at depths 0 through 32.
