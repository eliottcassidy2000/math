# The near-midpoint Witt rounding loss is equivalent to a Cramér-scale prime-gap bound

In the [two-neighbor near-midpoint Witt theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e787c843b4ddc4dc5d4effa9180947e376a94a9b/sources/effective-ridout-moving-midpoint-two-neighbor-prime-test.md) take total degree e=2ν+1. Write xν for the continuous minimum in the real prime-coordinate p≥2 and Eν=min_(p prime) Fν(p)−Fν(xν), with Fν=A_p/R_p. Then
```
 Eν = (15/2048 + o(1)) dist(xν, primes)^2 / ν^5 .
```
The interpretation at distance zero is exact equality. Thus the uniform actual-prime estimate (p_{n+1}-p_n=O((\log p_n)^2)) is **equivalent** to the single numerical assertion
```
 Eν = O((log ν)^4 / ν^5).
```
This does not prove either bound; it pinpoints the additional accuracy required of a dimension-count argument. The known change from the infinite-base value is order ν⁻³, two powers of ν coarser than the lattice effect here before log factors.

Indeed in t=1/p the curvature at all t between the real minimizer and either bracketing prime is uniformly ((15/4+o(1))/ν). Both bracketing primes are ((1+o(1))xν) by the [prime number theorem](https://dlmf.nist.gov/27.2.E10), and xν=4ν+O(1). Taylor with first derivative zero gives the excess at each bracketing prime as
```
 (15/8+o(1))/ν · ((p−xν)/(pxν))²
 = (15/2048+o(1)) (p−xν)² / ν^5 .
```
The exact two-neighbor test allows taking the minimum of these two comparisons, even when their distances almost tie.

For the reverse implication, the centers xν form a bounded-distance net: take ν to be a nearest integer to x/4 for any large real x. Hence the bound on Eν gives distance O(log²x) from every such x to a prime. Apply this at each midpoint between consecutive primes. The prime number theorem makes the midpoint asymptotic to the lower prime, so the logarithmic scale is unchanged. For the forward implication, the Cramér-scale gap bound directly bounds the distance of every xν to either endpoint of its containing prime-gap interval. This is a transfer of the actual-prime gap question only: it does not address the parity runs or the odd-prime divisibility runs in the iterated Gilbreath differences.
