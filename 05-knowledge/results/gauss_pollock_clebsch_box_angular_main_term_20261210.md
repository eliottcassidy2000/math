# The Clebsch-line collision main term in the actual Pollock box

Count unordered pairs of distinct sorted centered integer quintets of the form (−b,−a,0,a,b), 0≤a≤b≤R, with equal square moment. Write it as C_box(R). Then
```
C_box(R) ∼ (log 2)/π² · R² log R.
```
This is the actual coordinate cutoff, not [Euler's radial norm cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796925844841169), which gives coefficient 1/16. Only the line/line sector of the zero-cube slice is asserted. [Clebsch line geometry and the off-line bound](https://github.com/eliottcassidy2000/math/commit/081363447009f63d55539ba5591dc3b6cde68514) are separate.

## Nonconstant angular modes have only linear second moment

Put a_k(n)=(1/4)Σ_(z∈Z[i], |z|²=n) (z/|z|)^(4k). These coefficients are real by conjugation; a_0(n)=r_2(n)/4. Unique factorization in the Gaussian integers makes them multiplicative. Let A_k(X)=Σ_(n≤X)a_k(n). By comparing the disk lattice sum to the area integral in unit squares,
```
A_0(X)=πX/4+O(sqrt(X)),      A_k(X)=O_k(sqrt(X))   (k≠0).
```
Indeed the angular character has zero disk integral for k≠0; away from the origin its gradient is O_k(1/|z|), summable over squares in the disk up to O_k(sqrt(X)). The boundary loses only O(sqrt(X)) squares, and the origin is harmless.

The exact Euler-factor identity for any integer k is
```
Σ a_k(n)^2 n^(−s) = [Σ a_0(n)n^(−s)] [Σ a_(2k)(n)n^(−s)]
                    / (ζ(2s)(1+2^(−s))).
```
For a split rational prime, put p=π_p conjugate(π_p), v=(π_p/|π_p|)^(4k), T=p^(−s). Then a_k(p^j)=Σ_(h=0)^j v^(2h−j). Expanding the geometric series gives the square generating function (1−T²)/[(1−T)^2(1−v²T)(1−v^(−2)T)]. This agrees at v=±1 too by polynomial continuity. Inert primes have one contributing term in even degrees; at 2 the square of the sole unit-phase term is 1 in every degree, explaining the extra correction.

For k≠0 the convolution a_0*a_(2k) has sum O_k(X) by splitting the hyperbola at sqrt(X). In the a_(2k)-short part, the main term is O_k(X) since Σ a_(2k)(n)/n converges by its partial-sum estimate; the error is O_k(X^(3/4)) by |a_(2k)|≤a_0 and partial summation of A_0. The other part and the subtracted square are O_k(X^(3/4)). The correction from 1/(ζ(2s)(1+2^(−s))) has coefficients with finite sum after weighting by 1/n (expand square-supported Möbius and alternating powers of 2). Thus
```
Σ_(n≤X) a_k(n)^2 = O_k(X),  k≠0.
```
Compare the radial second moment Σ r_2(n)^2∼4X log X. At its leading scale every nonconstant angle mode is negligible in L², even though individual n can have biased angles.

## Put the angular section back into the box

For a fixed 90-degree-invariant angular indicator A that is a union of arcs, its angular count has main term |A|/(2π) times r_2(n), in the leading second-moment scale on any fixed radial band. First prove this for any continuous test by uniformly approximating it by angular trigonometric polynomials and averaging the approximation over quarter turns. The nonconstant modes have L² size O(sqrt(X)) for a fixed polynomial. A uniform approximation error ε has L² size at most ε times the radial count's L² size because the pointwise error is at most εr_2(n). Approximate the arc indicator above and below by nonnegative continuous functions with means approaching its angular fraction, and use the radial second moment on the band's two endpoints.

For squared scaled radius t=n/R², the box angular fraction is 1 for 0<t≤1, and
```
m(t)=(4/π)arcsin(1/sqrt(t))−1      for 1<t≤2.
```
It is zero thereafter. These angular sections are nested in t; partition [0,2] into fixed radial bands and sandwich their counts by the angular sections at the two band endpoints. Refining the partition gives
```
Σ_n r_(2,box)(n;R)^2 ∼ 4R² log(R²) ∫_0^2 m(t)^2 dt.
```
The integral equals 16 log(2)/π². Indeed set u=arcsin(1/sqrt(t)) for the second portion and integrate by parts once; the first portion cancels the boundary term, leaving (8/π)∫_(π/4)^(π/2) (4u/π−1)csc²u du. Integration of the last expression gives the claimed value.

Except on square norms or twice-square norms the count of sorted line quintets is r_(2,box)/8. There are just O(R) exceptional norms, and the divisor bound r_2(n)=O_ε(n^ε) makes the correction negligible to the second moment. Passing to unordered distinct pairs divides the second moment by two, up to subtracting the O(R²) first moment. The leading coefficient is (1/16)∫m²=log(2)/π².

## Exact finite box counts (not used for the asymptotic)

```python
def box(R):
    counts = [0]*(2*R*R+1)
    pairs = 0
    for a in range(R+1):
        for b in range(a,R+1):
            k = a*a+b*b
            pairs += counts[k]
            counts[k] += 1
    return pairs
assert [box(r) for r in (64,128,256,512)] == [621,3196,15754,75352]
```
