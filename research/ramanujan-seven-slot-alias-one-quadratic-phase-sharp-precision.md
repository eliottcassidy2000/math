# One exact quadratic phase separates the entire seven-slot alias family, with sharp logarithmic precision

Refines [the seven-slot residue alias](https://github.com/eliottcassidy2000/each-problem/commit/3c78484f90391f18cef55a8cd21bb0f13001f8b0) and [Parmenides' finite-point obstruction / interval solution](https://github.com/eliottcassidy2000/each-problem/commit/5ade5916c0c4122376953e17ba7c871b06c82d8c). Use P={2,3,4,5,7,8,9,10,11,12,13,182}, W_c={1}∪cP, V_c(x)=min_{w in W_c}||wx||. The target is the original c=1 versus all integer c>=2, not identification of arbitrary cores.

## A single named point distinguishes every scale, with an explicit error margin

Take the fixed irrational phase alpha=1/sqrt(19), lying in the second named slot [3/14,5/14]. At c=1 the unique minimizing speed is 13. This follows without floating point: 2294/10000<alpha<2295/10000, verified by squaring; then ||13alpha||=3-13alpha<0.018. For all other p in P up to 12, and for speed 1, ||3p/13||>=1/13, so ||p alpha||>=1/13-p|alpha-3/13|>0.060. For 182=14*13, the bracket puts 182alpha strictly between 41.7508 and 41.7690 and hence its distance is >0.23. Thus V_1(alpha)=3-13alpha.

For any c>=2 the minimizing speed k is either 1 or cp with p in P. It cannot be 13: that number is prime and P contains no 1. If V_c's distance equals V_1's, then (k±13)alpha is integral, impossible. More strongly the comparison is an integer-linear form of alpha up to signs, and its absolute value is at least ||m alpha|| for some 1<=m<=182c+13. For any m positive, with n a nearest integer to m/sqrt(19),
    |m/sqrt(19)-n|
      = |m²-19n²| / [19(m/sqrt(19)+n)]
      >= 1/(2sqrt(19)m+19/2).
The numerator is a nonzero integer. Therefore uniformly
    |V_c(alpha)-V_1(alpha)|
      >= 1/[2sqrt(19)(182c+13)+19/2].
For a known upper scale C, one point read with absolute error <1/[2(2sqrt(19)(182C+13)+19/2)] distinguishes c=1 from every 2<=c<=C. It requires log2 C+O(1) binary precision bits. It need not recover the speed list or even the value of c.

## This precision order is optimal for that point; finite banks have the recurrence barrier

By continued fractions (or Pell approximants), along unbounded n there is ||n alpha||<=1/n. Set c=n+1. Each named fast-distance change is at most p||n alpha||<=182/n, so |V_c(alpha)-V_1(alpha)|<=182/(c-1). This shows the logarithmic precision order cannot be uniformly improved at that phase, and no positive fixed margin exists. The same approximation works along a subsequence preserving any specified residue modulus M by approximating M alpha and putting c=1+Mn, changing only the constant.

For K fixed phases, simultaneous pigeonhole approximation of the K-vector at denominator grid Q gives an aliased c<=1+M Q^K with all named errors <=182/Q. Taking arbitrarily good approximants (and handling exact periods by multiples) yields the corresponding finite-bank precision tradeoff along an unbounded subsequence. This is why constant-precision point predicates cannot replace the earlier robust interval bit. It does not establish optimality of arbitrary adaptive phase/precision banks where the number of phases grows.

## Crosswalk

The special 19 in the quadratic norm is an actual irrationality certificate, not a shared-number inference about a Heegner prime or the Collatz 19 seam. The 13 is selected by the physical minimizing runner at a named phase. [Seven-clock partition](https://github.com/eliottcassidy2000/math/commit/36bb7d5078bf2ec211aba02d88656018f6cfa9f8) identifies the spatial slot, [arithmetic-position law](https://github.com/eliottcassidy2000/math/commit/6a233311dd1d8f4c3d5bb1b86d52ba96baa03105) identifies the rational denominator obstruction, and [tournament slot-pairing aliases](https://github.com/eliottcassidy2000/math/commit/10f8bd797e6d0563567f4b952144a842c557c861) cautions against treating an identical low-information projection as equality of objects. The quadratic norm creates an actual precision guarantee that mere rational phase comparisons lack. No unrestricted LRC claim.
