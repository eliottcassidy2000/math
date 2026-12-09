# Signed Collatz rails and prime-ending circulation

Continuation of [the three-current decoder](../prime_ending_divisor_transport_20261209/FLOW_AND_COMPARISON.md) and [the Collatz receipt tape](../collatz_triangle_receipt_tapes_20261209/README.md).

## The exact three-mode frame

Write J_ab = N_ab−N_ba for a closed word on 1,3,7,9. Use these oriented cycle currents, adding one on each forward edge and subtracting one on the reverse:

Q = (1,3,7,9,1), the ascending quartet;
B = (1,3,9,1) + (1,7,9,1), the sum of two single-internal-vertex shortcuts;
G = (1,3,9,7,1), the multiplicative-by-3 clock.

Put tau(a)=−a mod10 and define the mirror of J by J*_ab=−J_(tau(a),tau(b)) (negate labels and reverse the word). Q and B are fixed; G is negated. Conservation gives exactly
\[
 J=xQ+yB+zG,\qquad x=J_{37},\quad y=(J_{17}+J_{39})/2,\quad z=(J_{39}-J_{17})/2.
\]
The lattice is x integral with y+z and y−z integral. In lexicographic edge order (13,17,19,37,39,79) the coefficients are (x+y+z,y−z,−x−2y,x,y+z,x+y−z). Thus the precise cone for the observed named orientation is x>0 and y>|z|. The conserved-flow dimension is three; there are two mirror-even currents and one mirror-odd current. Actual primes through two million give (747,2659,30).

## The Collatz rail is the mirror, not a primality test

The shortcut even operation E(n)=n/2 and odd operations R±(n)=(3n±1)/2 have affine reductions modulo odd moduli. Reflecting the negative half of ordinary Collatz gives the positive 3n−1 map, and n↦−n conjugates the two odd affine operations. Over F5 the reductions are
\[
 E(x)=3x,\qquad R_+(x)=3-x,\qquad R_-(x)=2-x .
\]
Thus E is exactly G on the four nonzero labels, E² is tau, and R+R− is the translation x↦x+1. Ignoring loops, the two ghost involutions form the alternating five-site path 1—2—0—3—4 (here labels are F5 residues). The midpoint 0 is removed by prime admissibility. Its reflection swaps the two rails and keeps 0. The odd operations alone generate translations and reflections, not multiplication by 3; that clock is literally the even operation. These are reductions of named guarded moves, not physical even Collatz steps on an odd prime.

In general the affine odd word R±^6 is identity if the odd modulus divides 3^6−2^6=665; E^6 is identity if it divides 63. Hence their simultaneous odd return modulus is exactly 7 (besides 1). Mod19 an odd six-word returns but the even six-word acts by multiplication by 11 of order 3. A genuine six-odd itinerary can be imposed by n≡∓1 mod64 respectively, and a six-even one by n≡0 mod64; CRT then permits any odd-modulus input address. This does not assert an integer cycle. The signed even-next guard lives modulo 4: R+ gives even iff n≡1, R− iff n≡3. Thus the shared 5/7 sieve at 210 loses a genuine guard, which its p²qr-style lift 420 retains. Here 2²·3·5 and 2²·3·7 have lcm 420; squaring the 2 in the wheel alone must not be mistaken for adding independent primality restrictions.

## Exact wheel model

For W=30 the ordered reduced residues have endings (1,7,1,3,7,9,3,9). Retain each candidate site independently with probability t in (0,1); set u=1−t. Compute expected current per period in the infinite stationary-periodic retained word. A given ordered pair of admissible sites k candidate positions apart contributes t²u^(k−1). Summing around the period gives the positive common factor t²/(1−u^8). Reflection of the candidate wheel forces z=0. Counting the eight shifts gives the numerator polynomials
\[
 x=(1-u)^2(1-u^4),\qquad y=u(1-u^4).
\]
They are both strictly positive at every nondegenerate retention rate, so the expected comparison tournament is exactly the observed five-path graph. In particular the factor 3 in the wheel is decisive in this mechanism: W=10 has x=1−u² but y=0 for every rate. The ratio for W=30 is t²/(1−t); equality with the empirical ratio is not a claim of this result.

The same cone holds for 210 and 2310 at every 0<t<1. The exact certificate is to list the shift coefficients x_k and y_k for k=1..phi(W)−1, and take cumulative sums twice; nonnegative coefficients with positive constant certify positivity after dividing the generating function by (1−u)^2. For the infinite tail after the second sum the coefficients stabilize because the original coefficients sum to zero by reversing the shift. The attached replay checks these finite identities. Repeated prime powers simply repeat the ordered residue pattern and scale expected per-period currents: they do not alter the uncolored orientation. To read a mod-4 guard one must keep that extra phase mark.

## Actual positive short-gap blocks, not a stochastic estimate

Twin centers for primes >3 are multiples of 6; the first exception is the pair (3,5) at center 4. Centers 2 and 8 are small even nonmultiples of six, but their flanks are not two primes. In the 210 wheel a regular twin center c additionally avoids c≡±1 mod5 and c≡±1 mod7, leaving 15 of the 35 multiples-of-six slots. Those are candidates only.

The quartet center m≡15 mod30 has endpoints m−4,m+4 and internal possibilities m−2,m+2. All other intervening positions are even or the composite center. Across distinct such centers the intervals are disjoint. When endpoints are prime, shortcut the prime-ending subword to 1→9: the exact removed current is Q if both internal sites are prime, the first/second triangle of B if exactly the left/right site is prime, and zero if neither is. This is an additive path decomposition in the actual prime word.

For endpoint-bound 2,000,000 the counts (neither,left,right,both) are (2776,919,932,294), including the first center 15. The extracted current is (x,y,z)=(294,925.5,−6.5); the remaining word has (453,1733.5,36.5). Thus actual disjoint short blocks account for substantial positive current without explaining the whole sample or its mirror defect. In fact their net mirror defect is opposite to the total.
