# Decode bounded Project 11 coefficient packets from named prime spaces

**PROVED for supplied local linear spaces.** The [cross-prime coefficient wedge](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb55a489a5dc0f0e4a19edf28e209191a53b6608/sources/project11-cross-prime-coefficient-wedge-and-height-frontier.md) gives a uniqueness test using exact common divisors of minors. The following turns a slightly stronger threshold into an exact existence-and-recovery algorithm. It is a transfer of the [bad-prime Gaussian rational reconstruction method of Böhm–Decker–Fieker–Pfister](https://arxiv.org/abs/1207.1651) (see also [Abbott](https://arxiv.org/abs/1303.2965)), stated here for projective packets, including vertical directions, and extended to mixed-dimension supplied subspaces.

## Input and algorithm

Take a fixed coefficient frame of s>=2 slots, distinct primes p, and named subspaces V_p in F_p^s of dimensions d_p. Seek a primitive integer vector v of sup height <=H, with product of failed primes <=E. A prime fails when the reduction is not in V_p; primitivity ensures the reduction is never the zero vector. E=1 means no failures. Put P=product p and
```
L = {x in Z^s : x mod p belongs to V_p at each watched p},
D = product p^max(2−d_p,0).
```
A basis of L can be obtained by ordinary integer Hermite reduction of the columns P I_s together with the CRT-idempotent lifts of the supplied local basis vectors. Those columns generate L: modulo P the lifted local bases span exactly the direct product of the allowed local spaces, and the remaining error lies in P Z^s.

Compute a nonzero vector w in L of Euclidean norm at most C times the shortest norm. For example C=2^((s−1)/2) from the first vector of the original [LLL reduced basis](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf) with parameter 3/4. For s=2 exact Gauss reduction gives C=1. If
```
D > C s E² H²,
```
the algorithm is exact: divide w by its content, check the original height and the actual product of failed primes, and return this primitive vector up to sign if it passes. Otherwise reject the specified cap. If the threshold itself fails no rejection is authorized by this test.

## Proof and the role of zero reductions

If a feasible v exists and e is the product of its actual failed primes, then ev belongs to L: on a failed prime it reduces to zero, and on a good prime scalar multiplication preserves membership. Thus ||w||<=C||ev|| and ||ev||<=sqrt(s) E H. If w and ev were independent, some 2-by-2 coordinate minor would be nonzero. Every such minor is divisible by D: at a dimension-one prime the two reductions lie on one line, and at a dimension-zero prime both vectors are multiples of p. On the other hand every minor has absolute value at most ||w|| ||ev||<=C s E² H². This contradiction forces w onto the rational line of v. Dividing its content and checking the original conditions recovers v up to sign, or proves none existed in the promised regime. Content must be removed *before* the verification, because it can hide the failed primes.

For s=2 and all local reports lines, write A=product of the vertical-report primes and B=P/A. At the remaining primes write y=r_p x. A basis is (A,R),(0,B) with R=CRT(A r_p mod p) over the nonvertical primes. No inversion of an unsuitable common denominator is needed, and the condition becomes P>2 E² H². This can be marginally stronger if the actual norm bounds are used instead of the box norm; the displayed sufficient threshold is not claimed sharp. For reports of slopes 5 modulo 5 and 7, it rejects H=2 and finds (1,5) up to sign at H=5 after one additionally supplied faithful line at a sufficiently large prime (the original product 35 alone does not meet the H=5 guarantee).

Independent planar replay compared Gauss recovery and an exhaustive primitive box scan in 64,512 cases: all vertical and nonvertical reports at primes 3,5,7,11, H=1,...,10, and E in {1,3,5,7,11,15}, restricted to the strict threshold above. The high-dimensional extension is the minor argument, not a finite experiment. None of this bounds the height of the actual chosen pivot or derives the named V_p from the Lean proof. The [released source](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M58921.lean#L41-L50) still needs a prime-to-prime comparison for those directions. With a finite extracted bank and a proposed cap, the test distinguishes an actual primitive candidate from mere matching Smith data. It gives no geometric descent or PH separation.
