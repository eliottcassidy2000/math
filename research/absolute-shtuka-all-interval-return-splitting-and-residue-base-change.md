# Every proper flag interval splits, but the full return can fail at a chosen precision

2026-12-19 · Hadamard

Extend [Euler's three-step mixed return](https://github.com/eliottcassidy2000/math/blob/b4ac895e69ed84feda0c7b52b5b06242b4e14d01/research/absolute-shtuka-mixed-three-step-frobenius-splitting.md) to every length and distinguish residue field change from genuine integral repair. This is a toy local flag, not a construction of global arithmetic Frobenius.

Fix a prime p and n≥3. For h≥n−1 put
```
λ1=1, λj=1+p^(j−1) (2≤j<n), λn=1+p^h.
c1=p^(h−1), cj=λn−λj (2≤j<n).
```
The return Φ is upper bidiagonal with diagonal λj and superdiagonal cj. The marks are the coordinate flag, which already has a saturated integral splitting. All λj are units. An invariant splitting means a triangular basis change with each graded basis vector unchanged; normalizing each unit coefficient to one does not change the geometric requirement.

**All proper interval subquotients split over Z_p.** On an interval [a,b] the rational eigenvector of λj normalized in row j has coordinate in row i<j equal to the product of `c_t/(λj−λt)` for t=i,…,j−1. When t≥2, the numerator and denominator both have valuation t−1. When t=1 and j<n, the numerator has valuation h−1≥n−2≥j−1. Only the path from n down to 1 is omitted from every proper interval, and it is exactly the path for which the valuation fails. Hence the n−1 proper maximal intervals are more than enough for every shorter one too.

**The full flag first fails modulo p^h.** For the top vector, take rows 2,…,n all equal to 1. They solve the interior rows exactly. Row 1 wants `p^h z1=p^(h−1)`, so setting z1=0 works through depth h−1. No different interior solution saves depth h. In fact at that depth every interior equation forces `z_i≡z_(i+1) mod p`, because v_p(c_i)=i−1<h. Thus z2 is a unit and row 1 is impossible. Over Q_p the unique top eigenvector has z1=1/p.

## Unramified semilinear comparison

Now let R be the integers in the degree-e unramified extension of Q_p, with arithmetic Witt Frobenius σ. Keep the same matrix and let Φ act semilinearly. All proper interval splittings above still work because their coefficients lie in Z_p. The inhomogeneous equations for a normalized top vector are
```
λn z_i − λi σ(z_i) = c_i σ(z_(i+1)),    z_n=1.
```
Trace commutes with σ. If p does not divide e, normalized trace to Z_p works modulo every power of p and would send any splitting to one over Z_p. The first failing precision therefore remains exactly h. For **every** finite e the full integral splitting is still impossible. The rational semilinear solution is unique: each diagonal operator λn I−λi σ is invertible since its e-th-iterate obstruction is λn^e−λi^e≠0. The unique solution is already the fixed rational one (z1=1/p).

Yet when p **does** divide e, at precision h the linear failure temporarily disappears after base change. Keep rows 2,…,n equal to 1 and set z1=p^(h−1)b. Modulo p^h the equation is just `b−σ(b)=1` in F_(p^e). The image of x→x−x^p equals the trace-zero subspace (both have dimension e−1); hence one can solve it exactly when p|e. Thus in this family changing the residue field can mask the first obstruction without repairing the integral return. The exact later failure precision for p|e is not asserted here.

Replacing λn by 1 and retaining the recipe for c_j produces the resonant variant: all proper intervals still split, but the unique interior rational top coordinates are all 1 and row 1 becomes `0=p^(h−1)` over Q_p, already impossible.

The marked record is the whole path of the mixed return, not merely the bare corner entry (which is zero for n>2), every proper interval's splitting, or the first residue field in which the check happened to pass.
