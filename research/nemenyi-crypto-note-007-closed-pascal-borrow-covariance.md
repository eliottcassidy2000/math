# Closed Pascal borrow clock: sharp pair covariance and all marked intersection counts

Circular pass 49, directory 000007 (manifest only, source cryptographic implementation methods excluded). Pure combinatorial arithmetic.

For a base-p digit d∈{0,…,p−1}, p≥2 integer, define M_d=[[d+1,p−1−d],[d,p−d]]. Its row and column labels are incoming and outgoing borrow bits; each entry counts admissible input digits in the corresponding transition. Mark an outgoing borrow by a variable z on column 1. The trace of the cyclic product enumerates closed borrow paths, including each choice of input digits. For prime p, the open 00 channel is the Kummer binomial valuation polynomial, and its closed counterpart is a cyclic symmetrization; the following proof needs only digit counting.

**All joint intersections.** Given nonempty named boundary set J, split the cyclic word into successive nonempty segments. For each segment of length a, read its little-endian digit integer n (digits appear in traversal order), and set P=p^a, u=P−n. Then the number of closed trajectories having borrow=1 at every named boundary in J is exactly ∏u. The total number is p^L+1, with L the word length.

Proof: M_d has row sums p and determinant p. Every segment product therefore has row sums P and determinant P, so has shape [[P−u+1,u−1],[P−u,u]]. Its 00 entry is n+1: starting with zero borrow, final zero occurs precisely for input segment integer at most n. Thus u=P−n. Trace of entire product is P+1 because eigenvalues are P and 1. Marking the boundary state 1 forces the 11 entry in every consecutive segment product, giving the intersection count. Among other consequences the full marked multivariate law follows by Boolean inclusion-exclusion. The scalar first derivative is L p^L−(p^L−1)(sum of digits)/(p−1), since rotating all segments counts each digit once at each place.

**Exact positive covariance at every pair of boundaries.** Let the two intervening segment products have row sums P,Q and 11 entries a,b. On the uniform closed trajectory space, set X,Y to the two borrow bits. Matrix multiplication yields joint numerator ab and marginal numerators P(b−1)+a and Q(a−1)+b. The exact covariance is
```
Cov(X,Y) =
[Q a(P−a+1)+P b(Q−b+1)−PQ]/(PQ+1)^2.
```
In particular
```
PQ/(PQ+1)^2 ≤ Cov ≤
[Q floor((P+1)^2/4)+P floor((Q+1)^2/4)−PQ]/(PQ+1)^2 .
```
Both are sharp over digit words with those segment lengths. The minimum demands a∈{1,P} and b∈{1,Q}, i.e. each segment individually all max digits or all zero. The maximum occurs for the nearest integer(s) to (P+1)/2 and (Q+1)/2 independently. These follow by minimizing and maximizing the two separate concave quadratics on the full integer intervals. Strict positivity distinguishes the closed clock from two independent open segments, even when segment labels are opposite extremes. For a long balanced pair covariance is of scale 1/P+1/Q, whereas the minimum is of scale 1/PQ.

Replay: 38,910 segment-size and endpoint combinations for p=2…7, length2…6, segment entries capped at40, exactly checked the covariance numerator and lower bound. All joint-intersection counts follow algebraically at any length.

Archive links: [Pascal Smith reversal](https://github.com/eliottcassidy2000/math/blob/4e48c0bc42889515cbe46f48572f854b3e1ce929/research/pascal-carry-odd-prime-local-smith-form.md) separates boundary order; [Mersenne carry face](https://github.com/eliottcassidy2000/math/blob/4e48c0bc42889515cbe46f48572f854b3e1ce929/05-knowledge/results/gauss_thue_morse_mersenne_face_higher_carry_digits_20261212.md) separates extremes from middle digits; [binary carry fold height](https://github.com/eliottcassidy2000/math/commit/9310729bedb318076fe48a00b3762631cf9e8c7a) retains joint entropy rather than only pooled means. The marked closure formula specifies exactly what new correlation enters via cyclical identification. It does not claim Gilbreath or any computational security result.
