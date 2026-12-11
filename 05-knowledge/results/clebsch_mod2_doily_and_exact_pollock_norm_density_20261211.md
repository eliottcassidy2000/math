# The dyadic Clebsch doily and the exact fixed-sum Pollock norm density

Let H = {x in Z_2^5 : sum x_i = 0}, C = sum x_i^3, and Q = (sum x_i^2)/2 = -sum_{i<j} x_i x_j on H. This is the five-slot centered shell in the [prime-five calculation](https://github.com/eliottcassidy2000/math/commit/f4bb5290d8c28d027e2b7a98695b6b8d19702aa2), not the unsliced Pollock problem. The order of operations matters: the smooth reduction of C does not make the simultaneous norm problem smooth.

## Exact law

Write N_k^*(d) for primitive solutions of C = 0 and Q = d modulo 2^k in H/2^kH. For **every k >= 5**, N_k^*(d) = 2^(2k) g(d), where
       
| Parity support | Norm condition | g(d) |
| :-- | :-- | --: |
| 2 odd slots | d = 1 mod 8 | 5/2 |
| 2 odd slots | d = 5 mod 8 | 15/2 |
| 4 odd slots | d = 2 mod 8 | 15/4 |
| 4 odd slots | d = 14 mod 16 | 5/2 |
| either | all other residues | 0 |

Every supported 2-adic norm is attained. If d != 0 and d = 2^(2r) u with v_2(u) = 0 or 1, the full local density, normalized as 2^(-2k) times the number of solutions at level k, stabilizes at **2^r g(u)**. Thus the dyadic multiplier is not just a norm-image obstruction: in the two odd supported classes the densities differ by a factor of three. The only exact d = 0 solution over Q_2 is x = 0, since the table rules out a nonzero primitive zero-norm vector and homogeneity permits division by 2.

## Why a finite table governs all levels

By symmetry choose the eliminated coordinate e even and a pivot a odd. The other three coordinates vary freely on a prescribed residue ball modulo 8, with e the negative sum of a and the free coordinates. The pivot derivative of C is 3(a²-e²), a unit. Therefore each primitive residue with C = 0 modulo 8 gives one integral implicit chart on C = 0, and for finite k its reductions are in bijection with the three free coordinates in the chosen residue classes modulo 8. More concretely, at a chart center solve for a exactly by ordinary Hensel. Taylor expansion around that center solves for a as a power series in the free increments with Z_2 coefficients: each new coefficient is solved by dividing by the unit pivot derivative. It converges on increments in 8Z_2 and may be centered at any point of the same chart.

For a free coordinate b the resulting partial derivative of Q is
       
    (b-e) - (a-e)(b²-e²)/(a²-e²) = (b-e)(a-b)/(a+e).

Its dyadic valuation is that of the difference between b and the pivot of its own parity (a if b is odd, e if even). Let v be the minimum over the three coordinates. Always 1 <= v <= 2:
- With two odds, if all same-parity coordinates agreed modulo 4, the zero-sum relation would force the even residue to be 2 modulo 4. Then C would be 2 modulo 4, a contradiction.
- With four odds, if all same-parity coordinates agreed modulo 8, the sum of the odds would be 4 modulo 8. Their cubes equal them modulo 8, and the single even cube is zero modulo 8. Again C cannot vanish.

The derivatives' minimum v, and a direction attaining it, are fixed on the modulo-8 chart. Q has fixed residue modulo 2^(3+v) throughout the chart because all linear changes have that divisibility and all higher Taylor changes are divisible by 64. Fix the other two free directions. Writing b = b_0 + 8z and subtracting the base value of Q, the quotient by 2^(3+v) is an integral power series in z with odd linear coefficient and even coefficients in degrees >= 2 (indeed the degree-j coefficient has valuation at least 3j-3-v). It is a bijective isometry on Z_2: difference quotients between two distinct arguments are odd, which gives injectivity on each finite quotient and hence surjectivity. Consequently the chart pushes uniform measure to uniform measure on one coset modulo 2^(3+v), known from level 5. On passing from level k >= 5 to k+1, the k-level free cube has eight lifts, and the extra norm bit keeps four of them in aggregate. Equivalently the free-coordinate total scales by eight and the density of any fixed norm residue halves. Summing charts gives exactly N_(k+1)^*(d) = 4 N_k^*(d mod 2^k).

For the imprimitive count, if x = 2^s y with y primitive and k >= 3s+5, the two reduced congruence levels on y are k-3s for C and k-2s for Q. Above level k-3s the unrestricted pivot lifts in the C congruence add 2^s, while fixing the extra s norm bits keeps fraction 2^(-s) of the free choices by the same isometry. Thus the number at mixed precision k-2s is 2^(2(k-2s)+s) g(d/2^(2s)); the four coordinates still lift by 2^(4s) to level k-s. Equivalently one can anchor the count at common level k-3s: from there, allowing arbitrary C digits while imposing the extra s Q digits on the resulting smooth charts multiplies the number by 2^(3s). In either description the final count at level k is 2^(2k+s) g(d/2^(2s)).

Here the mixed-precision assertion does not assume every off-shell normal direction gives the same small norm digits: for k >= 3s+5, fixing the normal offset C in 2^(k-3s) Z_2 changes none of the modulo-8 charts or their norm cosets modulo 32. The identical isometry applies to that offset. For fixed d != 0 and k sufficiently large, x = 2^s y forces 2s <= v_2(d); all the finitely many candidate s then satisfy the required precision. The table allows exactly s = r if there is any contribution.

## Finite certificate

The following exhausts the 32^4 base vectors and independently repeats the census at 64^4. Integer arithmetic modulo m is enough; e is kept as the exact negative sum before computing Q.

```js
for (const m of [32, 64]) {
  const N = Array.from({length:5}, () => Array(m).fill(0));
  for(let a=0;a<m;a++) for(let b=0;b<m;b++)
  for(let c=0;c<m;c++) for(let d=0;d<m;d++) {
    const e=-a-b-c-d, w=(a&1)+(b&1)+(c&1)+(d&1)+(e&1);
    const C=a**3+b**3+c**3+d**3+e**3;
    const Q=(a*a+b*b+c*c+d*d+e*e)/2;
    if(w && C%m===0) ++N[w][Q & (m-1)];
  }
  for(let q=0;q<m;q++) {
    const odd=q%8===1?5/2:q%8===5?15/2:0;
    const even=q%8===2?15/4:q%16===14?5/2:0;
    if(N[2][q]!==m*m*odd || N[4][q]!==m*m*even) throw Error(q);
  }
}
```

## What survives of the six-slot geometry at 2

Over F_2 all fifteen points of P(H) lie on the cubic. That does **not** imply that all 35 F_2 lines are lines of the cubic. For u, v in H(F_2), the restricted form C(su+tv) equals (s²t+st²)(u dot v); thus exactly the 15 totally isotropic planes for the nondegenerate alternating dot form are lines. Call a weight-two point ij and a weight-four point i∞ when i is its omitted coordinate. Orthogonality of distinct points is exactly disjointness of the corresponding edges in K_6, so points are edges and lines are perfect matchings. In each rational line there are exactly two weight-two points and one weight-four point. The latter five form the star at ∞. The norm mark therefore distinguishes one slot in the unmarked six-slot matching geometry, consistent with the pair-query discussion; the arithmetic mark further splits the two parity strata by the table above.

The surface is smooth even over an algebraic closure in characteristic 2: a singular point would have all five coordinate squares equal and hence all five coordinates equal, incompatible with their sum being zero unless all vanish. The line scheme over Z_2 is finite étale of rank 27: on each smooth cubic fiber a line has normal bundle O(-1) (adjunction) so it deforms uniquely, and the proper relative scheme has the usual 27 geometric points. The generic lines have 15 rational sheets and six quadratic pairs over Q(sqrt 5), as in the prime-5 calculation. Here x²-x-1 is irreducible and separable modulo 2, so each pair extends over the unramified quadratic ring Z_2[(1+sqrt 5)/2]. In contrast to the dual-number fibers at 5, there are no doubled lines at 2. Compare [Dolgachev–Duncan, Automorphisms of cubic surfaces in positive characteristic](https://arxiv.org/abs/1712.01167) for the geometric identification of the characteristic-2 Clebsch with the Fermat cubic.

The chart calculation reuses the archive's [finite Hensel peel](https://github.com/eliottcassidy2000/math/commit/77ea076e6b5aae58c538ad4b05309a9d4662d91a) as a proof pattern rather than an assumed lifting theorem; the [earlier dyadic Pollock shell defects](https://github.com/eliottcassidy2000/math/commit/2a77bea7aeb5f81a7f7c67948d26c390c8c93b7e) suggest keeping the parity marks separate instead of averaging them. This gives a local multiplier, not a global representation theorem.
