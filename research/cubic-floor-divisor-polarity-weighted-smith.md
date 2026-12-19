# One floor board, two kinds of divisor count

The notation is the archived [divisor trijection](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/trijection_reset_20261020/arithmetic.md): F counts nontrivial proper divisor *types*, U counts proper prime types, and S counts nontrivial proper squarefree types. This explains why F=U+S pairs prime tags with the nonsquarefree types F minus S, rather than treating U and S as disjoint. We connect the posed sums to the same divisor board, then keep the distinction between individually named rows and their weighted histogram. For context on residue graph compression see [Adjacency matrices of zero-divisor graphs of integers modulo n](https://msp.org/involve/2015/8-5/involve-v8-n5-p05-p.pdf); our relation includes zero and unit shelves and allows diagonal contacts.

## The three sums

For n≥2 write A for the cube-floor sum, B for the multiplication-floor sum, and C for the cube-root sum in the question with p replaced by n. The upper limit for C is H=(n−1)(n−2)=floor((n−1)^3/n). Write Z₃ for the number of residues x mod n with x³=0 mod n, including zero, and Z₂ for the number of ordered pairs of **nonzero** residues x,y mod n with xy=0 mod n. Then
    A = (n−2)(n−1)(n+1)/4 + (Z₃−1)/2,
    B = (n−2)(n−1)^2/4 + Z₂/2,
    C = (3n−5)(n−2)(n−1)/4 + (Z₃−1)/2.
In particular the three identities hold for every prime, including 2. The corrections are exact at composites.

For A pair k with n−k; for B pair (i,j) with (n−i,j). In each case the residues r and −r have representatives summing to n unless they are both zero. The unrounded numerator sums agree by sum_{k<n}k³=(sum_{k<n}k)². There is a simple common-area realization: take the grid of two choices of a two-element subset of [n]. In its product-of-triangles indexing, the block with the two maxima i+1,j+1 has ij cells. Instead group by the larger of the two maxima, k+1. The change from T_(k−1)² to T_k² is k³, since T_k−T_(k−1)=k and T_k+T_(k−1)=k². Both floor charges are thus made on partitions of the *same* unrounded integer area; it is precisely the remainder billing that differs. At primes A−B=binom(n−1,2).

For C, use the rectangle (k,t) with 1≤k≤H, 1≤t≤n−1. The cube-root count is its part t³≤nk. The complement t³>nk contributes floor(t³/n) minus one at each nonzero exact cube contact. Thus A+C=(n−1)H+Z₃−1. Using a strict floor on one side would lose this boundary correction.

## Read the divisor lattice from named row floors

For each nonzero row X=i, its full zero-column set, now **including column zero**, is (n/g)Z/n where g=gcd(i,n). It has size g, and there are w_g=φ(n/g) named rows of that type. Even the scalar row floor gives the label:
    2 sum_{j=1}^{n−1} floor(ij/n) − (i−1)(n−1) = g−1.
Indeed row residues pair by j↦n−j, with g−1 zero contacts among the nonzero columns. Shelf containment is exactly divisibility. The order of the shelves is the old divisor-count board; the floor total instead weights each shelf by its population. The cube contacts are the upward filter g divisible by ∏_{ℓ^a||n}ℓ^ceil(a/3). Hence
    Z₃ = ∏_{ℓ^a||n} ℓ^(a−ceil(a/3)),
    Z₂ = ∏_{ℓ^a||n} [(a+1)ℓ^a−aℓ^(a−1)] − 2n + 1.
The second count before subtracting the two zero axes is sum_i gcd(i,n), by the same shelf populations; it factors by CRT.

The older F=U+S matching acquires a genuine new defect if one demands a *zero-product seam* between its two shores. At p it is empty. At p³ the prime shelf p matches its nonsquarefree copy p² and both shelves meet the cube boundary. At p²qr the prime shore (p,q,r) and nonsquarefree shore (p²,p²q,p²r) each have three labels, but their zero-product matrix has just two ones: q against p²r and r against p²q. Its rank is two over every field. The marked repair is unique if the two working columns are kept: replace p² with pqr, the only proper zero-product partner for the row p. The repaired matrix is a permutation matrix. The column pqr is also the **only** proper cube-contact shelf at p²qr. Thus a balanced division of labels is not automatically a full-rank pairing; the missing direction is precisely what the cubic staircase records.

## Keeping the labels versus keeping just multiplicities

For divisors g,h of n (including endpoints) set K_(g,h)=1_{n|gh}, and W_(g,h)=w_g w_h K_(g,h). The same unweighted argument applies if both axes omit the endpoints. Reversing rows by divisor complement turns K into the divisor zeta matrix, which is triangular with ones on its diagonal; its inverse is Möbius inversion. More explicitly K^(-1)_(g,h) is μ(n/(gh)) when gh|n, and 0 otherwise, with both divisors in the retained, complement-stable family. This is exact reconstruction of a named shelf label over every field.

W is a different read: it counts all pairs of named rows and columns in a zero-product shelf cell. At n=ℓ^a, the weights are w_i=(ℓ−1)ℓ^(a−i−1) for i<a and w_a=1. Use the bottom-right unit to eliminate the last row and column. The residual entries, indexed 0≤i,j<a, are
    −w_i w_j  if i+j<a,   and 0 otherwise.
Every entry is divisible by c=(ℓ−1)²ℓ^(a−1). On the antidiagonal i+j=a−1 each entry is exactly −c. After division by c and column reversal, we have a triangular integer matrix with diagonal −1. Thus the exact Smith diagonal of the **weighted** board is (1,c,…,c), with c repeated a times.

For general n, the weighted board is a tensor product of these local boards by CRT. Taking the corresponding integral equivalences gives an explicit diagonal of products (sort prime by prime if invariant factors rather than an integral diagonal are wanted). At p³ the diagonal is 1 and three copies of (p−1)²p². At p²qr it is the tensor of (1,c_p,c_p), (1,(q−1)²), (1,(r−1)²), with c_p=(p−1)²p. The rank over a field of characteristic λ is the product of local ranks, a+1 when λ does not divide c and 1 when it does. That modular information loss comes from weighting the fibers, not from the named divisor polarity. This is an exact linear algebra distinction on the divisors, not an assertion about tournament Hamilton counts.

The floor identities including all correction terms were replayed for n=2,…,110. The weighted elimination was checked at 48 prime-power panels (six primes, exponents 1 through 8).
