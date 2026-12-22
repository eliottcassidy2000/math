# Signed odd-table cylinders: simultaneous interpolation gluing and the missing affine mark

## Statement

Take a fixed shortcut Collatz parity word of length L with a odd letters. On its unique residue cylinder x=r+2^L t one has T^L(x)=c+3^a t, where c=(3^a r+B)/2^L is the signed affine endpoint. The same formula holds for the signed-integer graph; for positive magnitudes on the 3x−1 shore replace B by −B. Put the signed table address M=4x+1, rather than identifying the two unsigned tables: its input and output marks are

    M=4r+1+4*2^L t,   M'=4c+1+4*3^a t.

Let t_i be arbitrary distinct integral parameters, with positive multiplicities e_i, and N=sum e_i. For integers h>0,b define the lattice J(h,b) in Z^N by all integral polynomials P evaluated at b+h t_i with their first e_i Hasse jets, scaling the jet of order j by h^j. (For simple evaluation e_i=1, there is no normalization.) Keep all row labels fixed. Then the following statements hold over Z, not just prime by prime.

1. J(h,b) is independent of b. Write J_h for it. If v_k is the marked Hasse packet of t^k at the t_i for 0<=k<N, then J_h has basis h^k v_k. Thus all h are simultaneously diagonal in ONE integral frame of J_1, including repeated-node jets.
2. J_h + J_g=J_gcd(h,g), J_h intersect J_g=J_lcm(h,g). If h,g divide neither one another, the exact relative decomposition inside their common join is

    J_d/J_h = direct sum_(k=0..N−1) Z/(h/d)^k,
    J_d/J_g = direct sum_(k=0..N−1) Z/(g/d)^k,
    J_d/J_lcm(h,g) = (J_d/J_h) direct sum (J_d/J_g),

where d=gcd(h,g); order-one factors are omitted. The last is the canonical CRT restriction map. In particular the signed pages have d=4, join J_4 and intersection J_(4*2^L*3^a); the physical common p=2 spacing 4 has not been mistaken for a new Collatz cost. The two relative Smith profiles have exponents L*k at 2 and a*k at 3 respectively and no other primes.
3. Put W=N(N−1)/2. The ambient index of J_h is h^W times that of J_1. The latter is |prod_(i<j)(t_j−t_i)^(e_i e_j)| (Hasse rather than ordinary jets), so the entire sample-dependent bad-prime correction cancels in the relative determinant, even if many parameter points collide modulo a small prime. In one fixed Euclidean row metric,

    covol(J_(4*3^a))/covol(J_(4*2^L))=(3^a/2^L)^W.

Every local prime ratio and this real ratio satisfy the exact product formula. No changing bases at different primes is involved in the relative statement.
4. This cofinal system is compatible under forgetting marked jet rows or reducing their multiplicities. Use the full polynomial evaluation definition, which surjects onto the smaller packet. With simple rows and arbitrary finite parameters the *absolute* Smith exponents at prime p are k*v_p(h)+nu_k, where nu_k is the valuation of prod_(i<k)(t_k−t_i) in a p-ordering of the chosen parameters. Thus the relative budget is independent of the sampling geometry although the absolute budget need not be.

## Proof

Translate the monic polynomial basis to (X−b)^k. The normalized Hasse evaluation at b+h t_i of degree k is exactly h^k binom(k,j)t_i^(k−j), including zero when k<j. Polynomial division by the monic product prod_i(X−b−h t_i)^e_i leaves a remainder of degree <N with all these jets unchanged. The v_k are Q-independent since a polynomial of degree <N with all those zeros of prescribed multiplicity vanishes. They are therefore a Z-basis of J_1 and h^k v_k a basis of J_h. The coordinatewise gcd/lcm and CRT identities prove (2). The confluent evaluation determinant can be obtained from the monic Newton basis with each t_i repeated e_i times; the triangular determinant has each ordered node pair difference precisely e_i e_j times, and unit diagonals within one node. This proves (3), including the Hasse factors. For simple rows, order parameters greedily by minimal p-valuation of the current Newton product. The monic Newton basis evaluates in a lower triangular matrix whose j-th column is divisible by its diagonal (the greedy property). After factoring the diagonal on the right, the remaining triangular matrix has diagonal ones over Z_p. The valuations are nondecreasing as successive factors are integral, so these are the Smith factors, with h^k added exactly. Row forgetting follows from polynomial division again.

## The crucial additional affine mark

The relative determinant certifies a crossing of the multiplier, not a crossing of one's original height, and the entire lattice ignores b. Keep the actual named linear coordinate (or one named anchor value of each chart) in addition to J_h. Once 3^a<2^L, the exact strict descent condition on the original cylinder is

    (2^L−3^a)t > c−r.

It is a single sharp first-hit gate, and the affine mark supplies precisely the term the determinant omits. Example from the earlier marked Ferrers wedge: the same eight-letter word maps 7 to 8 and 263 to 251. Thus x=7+256t maps to 8+243t. For N=4 the six pair directions give ratio (243/256)^6<1, but the t=0 anchor fails; all integer t>=1 descend because 13t>1. The page marks are 29+1024t and 33+972t, with exact common join J_4 and two disjoint Smith shores. For a noncontracting word, the same affine inequality remains valid but cannot certify the entire unbounded progression.

This is a comparison/gluing theorem on any supplied parity cylinder. It does not force a contracting cylinder to occur on every positive orbit, and does not construct the global arithmetic shtuka or prove Schanuel.

## Archive and peer transfers

- [Signed odd table first-crossing](https://github.com/eliottcassidy2000/math/commit/f2445d50c8b2b1bd941048a47b325ad17657e4e7): shared integer products need not mean a shared quotient ring. Here the common *interpolation lattice* genuinely exists.
- [Marked Ferrers carry](https://github.com/eliottcassidy2000/abstract-structures/commit/ad991b4bfed3307e406ddeb6050d7d8fa706b9d7): the named anchor carries the ordered weighted Ferrers sum and certifies the actual crossing, not merely the multiplier.
- [Sparse inverse-center Smith ordering](https://github.com/eliottcassidy2000/math/commit/fd7e7d7d2ef49c94aba6f5068c244c37fd443c38): the same greedy Newton valuation gives the absolute interpolation budget, while here it drops out of the relative comparison.
- [July confluent tournament Vandermonde](https://github.com/eliottcassidy2000/math/commit/c4e07d4d49ff4f6cbc43917f90294125431fc9ae): each pair contributes a difference; the determinant is the signed tournament polynomial, and coincident samples become marked jets rather than being discarded.
- [Integral Jordan/Smith comparison](https://github.com/eliottcassidy2000/math/commit/b7f1adf3acc7027abbe366ce01faa1eb79c44412) by Kaczynski: exact local factors and one integral ambient frame. Here the tower is built from sampling actual signed table charts, and the two prime shores are CRT complementary; the global product-formula charge is still exact, not abolished.
