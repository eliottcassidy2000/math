# One hidden Gilbreath switch can have arbitrarily unequal arithmetic weights

Use [Hadamard's protected switch](https://github.com/eliottcassidy2000/math/commit/14436ff94fb9f679fca0208ef968173ebfef1ba2), with ordinary point sets
\[
 H_6=\{0,4,6,12,16\},\qquad H_{10}=\{0,4,10,12,16\}.
\]
Adjoin one common even far point T>16. The resulting half-gap words still have identical first absolute-difference rows: the two protected end gaps are both 2 and the join to T is identical. Their parity words also agree. Yet the ratio of their prime-tuple singular series can tend to infinity, or to zero, at the sharp order log log T.

## Construction and constant

Let P_z be the product of primes <=z and choose T=6+P_z. The union of both enlarged tuples is admissible. For p<=z, T repeats the class of 6, so it does not enlarge the union's residue set; the original union is admissible. For p>z and z>=17, the point count is too small to cover all residues.

For 17<=p<=z, the six-point tuples H_6 plus T and H_10 plus T occupy respectively 5 and 6 classes. The common exponent of (1−1/p) cancels in the ratio of singular series. Each such local factor is (p−5)/(p−6); the small-prime ratio comes from (nu_6,nu_10)=(1,1),(2,2),(4,4),(5,6),(5,6),(5,6) at p=2,3,5,7,11,13. Mertens gives
\[
 \prod_{17\le p\le z}\frac{p-5}{p-6}
 \sim C_0\log z,
 \qquad
 \frac{p-5}{p-6}(1-1/p)=1+\frac{5}{p(p-6)}.
\]
Including the small factors, the leading constant is
\[
 C=e^\gamma\prod_{p\le13}\left[(1-1/p)\frac{p-\nu_6}{p-\nu_{10}}\right]
                 \prod_{p\ge17}\left(1+\frac{5}{p(p-6)}\right)
   \approx1.04317.
\]

For p>z, the original union's six residues are all distinct. If p divides T minus a shared mark, both counts change together. Otherwise only a divisor of T−6 or T−10 can distinguish the two branches. Here T−6=P_z has no such divisor, so the absolute logarithm of the remaining ratio is O(sum_{p>z, p|P_z−4}1/p)=O(1/log z) by omega_{>z}(P_z−4)<=log(P_z−4)/log z and log P_z=O(z). Thus the full ratio is asymptotic to C log z, also asymptotic to C log log T by the prime number theorem. With T=10+P_z the roles reverse; the small factors agree by reflection of the local motif.

## Sharpness for one shared exterior site

For any admissible even T>16, the ratio and its reciprocal are bounded by O(log log(3T)). To bound the ratio, retain only the favorable factors: above 16 they have p|T−6 and are at most 1+O(1/p), in fact the exact (p−5)/(p−6). Up to log T their product is O(log log(3T)) by the same convergent correction to Mertens. Above log T, the sum of reciprocal divisors is O(1/log log(3T)) because there are at most O(log T/log log T) such primes. Small primes cost an absolute constant on admissible tuples. The reciprocal is identical with 6 and 10 swapped.

Thus an arithmetic branch can be favored by a factor of order log log T even though the *whole future integer difference triangle and its parity read* agree. These are singular-series comparisons for fixed templates, not unconditional prime occurrences or a Hardy–Littlewood estimate uniform as T grows. Under the fixed-tuple asymptotic, consecutiveness inside each fixed template leaves the leading density unchanged by the standard fixed larger-tuple sieve bound.
