# The first chord layer has an exact Chan–Pak decoder
December 18, 2026. **Proved:** triangular inversion, sharp prime-power precision for a uniform square reader, and a shared-branch Collatz transport law. These are not a proof of Chan–Pak, the Gauss circle bound, or Collatz.

The illustrated rectangle gives R=b by equality of its diagonals. The outer chord joins (R,0) to (0,R), has length sqrt(2)R, and cuts the quarter-disk along x+y=R. Use one octant x≥y≥0 and retain only its *first* integer layer above the chord, x+y=R+1. This differs from using the total area of the disk or every row of the skew cap.

## A finite, triangular decoder

Take odd m≥3, R=2m−1, and let w(h) be any weights supported on positive odd h. The layer lies in the disk precisely when x,y≥2: the endpoints with smaller coordinate 0 or 1 lie outside, and the maximum of x²+y² over 2≤x,y≤2m−2 occurs at an endpoint and is at most (2m−1)². Odd gcd forces both coordinates odd, so the points of interest are exactly
    (x,y)=(m+2j,m−2j), 0≤j≤(m−3)/2.
At these points gcd(x,y)=gcd(m,j). Indeed the gcd is odd and divides both 2m and 4j; the reverse divisibility is immediate.

Let B_w(m) be the sum of w(gcd(x,y)) on the layer. Folding the residues j mod m by j↦−j fixes only j=0 and omits precisely the final representative j=(m−1)/2, which is a unit. Hence
    B_w(m) = w(m) + (1/2) Σ_{h|m, h<m} φ(m/h)w(h) − w(1).
Here φ counts the residues of exact gcd h. The diagonal coefficient is one and every other input is smaller. Given w(1), successive layers recover every odd weight exactly. For the Chan–Pak indicator w=1_{H}, compare with the expected indicator on positive odd integers except 7 and 21. The first additional missing m produces a deficit of exactly one at the single radius 2m−1, with the discrepancy located at (m,m). Larger radii can mix several gaps. This is a different observable from the archived bulk Gauss count; no Gauss error estimate is needed, and the decoder does not supply a tournament realizing m.

At m=21 the gcd bins 1,3,7,21 have sizes 5,3,1,1. The two known tournament exclusions remove the last two cells. This gives a bridge to the thread’s two-prime Paley discussion without confusing the number of vertices of a Paley construction with its number of Hamiltonian paths.

## Exactly how much table precision the layer needs

The cap offset appears in the signed-transpose table wedge as the diagonal square j²: the centered coordinates are ±2j, and 2 is invertible at odd moduli. If m is squarefree, that square mod m suffices. For general m put Q=m²/rad(m). From j² mod Q recover every min(e,v_p(j)) for p^e exactly dividing m: if the square vanishes mod p^(2e−1), report e; otherwise halve its visible valuation. This is sharp for a reader that must handle all integer j with one square modulo a fixed modulus. If its exponent at p is at most 2e−2, take j=p^(e−1) times a multiple of every other prime-power factor of the reading modulus, but coprime to p after dividing out p^(e−1). Then j and 0 give the same report but different p-valuations of the gcd. Sharpness here is universal, not a claim about minimal modulus for every finite layer. There is a layer alias already at m=25: (25,25) and (35,15) have j=0 and j=5, the same square mod 25 but gcds 25 and 5.

## What transports on the Collatz rail

For two odd inputs x,y on the same genuine accelerated branch with fixed sign and exponent k, their outputs F(x),F(y) are odd and
    (F(x)−F(y))/2 = (3/2^k) (x−y)/2.
For 3∤m this multiplies the squared report mod Q by an explicit unit square, so all gcd marks persist. When 3|m the truncated 3-valuation of the difference rises by one, up to its cap. This is a transport of the *difference register*, not a claim that the two points stay on the geometric first layer: the midpoint can move, and the odd table by itself neither checks the integer valuation gate nor certifies first descent.

## Archive mechanisms used
- [Sharp disk and Hamiltonian gcd observable](https://github.com/eliottcassidy2000/math/blob/195ca804eb00ef9c769931b6907f80a21ad43132/05-knowledge/results/prime_cycles_gauss_chanpak_20261129/CIRCLE.md): preserve the named gcd tag, but replace radial averaging by a single complete chord slice.
- [Circular chord tilings](https://github.com/eliottcassidy2000/math/blob/195ca804eb00ef9c769931b6907f80a21ad43132/05-knowledge/results/circular_chord_tilings_gauss_metagraph_20261208.md): keep midpoint and displacement separate; the former sets the slice and the latter lives in the unit-square register.
- [One-eighth multiplication table](https://github.com/eliottcassidy2000/math/blob/195ca804eb00ef9c769931b6907f80a21ad43132/05-knowledge/results/ramanujan_collatz_eighth_wedge_20261130/README.md): retain its diagonal stabilizer and separate the affine rule from the actual valuation gate.
- [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) records the underlying Hamiltonian-path conjecture.

Finite replay: enumerate each odd m from 3 through 501, then each integer pair x≥y≥0 with x+y=2m and x²+y²≤(2m−1)². Discard even gcds and histogram the remaining ones. Compare the entry at each odd divisor h of m with (φ(m/h)+[h=m])/2−[h=1]. All 974 divisor bins across 250 layers agree.
