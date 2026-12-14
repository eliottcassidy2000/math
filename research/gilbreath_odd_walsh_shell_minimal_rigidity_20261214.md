# The first unseen odd Walsh shell has a sharp size and a rigid extension threshold

Starting point: [the four-bit cancellation theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/c8eac6cca6f925cefedfe35b445e4b531f091dc8/cards/marked-ray-escape/lucas-four-bit-cubic-matching.md) and [balanced completion](https://github.com/eliottcassidy2000/math/blob/54028212c24a62295a1c58a2b8fada81020d2b52/research/gilbreath_cycle_three_bit_exact_tetrahedral_defect_20261214.md). We consider signed binary words with repetition; each site remains individually available for matching. An odd moment on S is the *integer* signed sum of the product of columns in S.

## First shell and the minimal board

Fix odd t>=3. Suppose every odd moment of degree below t vanishes, but one marked t-fold moment does not. Put L=2^(t-1). Project to the marked columns and let n(x) be the count of sign word x. Walsh inversion gives

    n(x)-n(-x) = T product_i x_i / L,

where T is the marked t-fold moment. Thus T is a multiple of L, and N>=L. After negating one column if needed, at equality the projected board consists of every even-parity word once. This attains the bound. The first quintic invisible to the lower odd moments needs 16 sites, not eight.

Moreover at N=L every additional binary column is a signed copy of a marked column. To see this, identify the sites with P={x: product x_i=1}. Characters of P are indexed uniquely by even subsets of the marked coordinates; complementary subsets represent the same character. Mixed lower odd moments say the additional column is orthogonal to the characters of even degree at most t-3, leaving only the t characters of degree t-1, which on P are the singleton functions x_i. Therefore the additional column is f(x)=sum a_i x_i. Since f²=1 and the pair characters x_i x_j are distinct and nonconstant on P, a_i a_j=0 when i!=j; hence f=±x_i.

In this minimal board, gather all weighted columns according to the marked column they repeat, with total prices W_i. Median bill M=L sum W_i/2. Every paired edge must miss some coordinate (the exact opposite is odd parity), so the absolute matching deficit is at least (L/2) min W_i. Match by flipping the other t-1 marked bits to attain equality. This specializes to the K4 tetrahedral obstruction at t=3 and the 16-site quintic at t=5. All lower odd marks are blind to this deficit.

## How many extra sites buy a genuinely new direction?

Between L and 2L sites, still assume all smaller odd moments vanish. Then T=L after the same sign normalization and the projected board is the parity half plus s=(N-L)/2 antipodal pairs. For x in P, the combined class {x,-x} has 1+2s_x sites. Fold any extra column y on these classes by setting

    h(x) = sum_{v: marked(v) in {x,-x}} y(v).

Call the direction new if h is not ±x_i. This definition discounts added antipodal copies that need not carry identical physical signs. As before all character coefficients below even degree t-1 vanish, so h=sum a_i x_i. Each h(x) is an odd integer and |h(x)|<=1+2s_x. Flipping two marked signs shows a_i+a_j and a_i-a_j are integers (all four sign pairs occur on P). Thus all a_i are integers or all are strict half-integers. Since t is odd and h(1,...,1) is integral, the latter is impossible. Their sum is odd.

The expectation of |h| on P is its expectation on all independent fair sign words: negation changes parity but preserves |h|. If h is new, this expectation is at least 3/2. Indeed the expectation is nondecreasing in any coefficient magnitude by the identity (|z+a|+|z-a|)/2=max(|z|,|a|). Three nonzero integers already give at least the three-unit value 3/2. A single nonunit coefficient has magnitude at least 3 by oddness, and two nonzero integers have expected absolute sum equal to their maximum, at least 2 by oddness. Consequently

    N >= sum_{x in P} |h(x)| >= 3L/2.

Sharp realization: let h=x_1+x_2+x_3. At the L/4 classes where all three signs agree add one antipodal pair; elsewhere add none. Put y=sgn(h) on all sites in each class, so its folded sum really is h. The added opposite rows preserve every seed odd moment and no mixed odd moment below t sees h. Thus the first new folded direction appears at **24** for a quintic and **96** for a septic. Construction replay for t=3,5,7,9,11 checked all smaller odd moments (sizes 6,24,96,384,1536).

At the threshold h for any new column must be a sum of three signed marked coordinates: five nonzero coefficients already give expectation >=15/8; four nonzero coefficients require one magnitude >=2 by oddness and then give >=9/4; three with one >=2 give >=2. The classes with extra pairs are exactly the ones where those three signed coordinates agree, because the pointwise inequalities for |h| sum to equality. There can be only one new folded direction up to sign: the indicator of the extra-pair classes is (1+z_1 z_2+z_1 z_3+z_2 z_3)/4 for the chosen signed triple z. The distinct pair characters on P recover the triple and all pair signs. In every class the extra column is physically fixed by sign(h), since all its summands must attain equality simultaneously.

## Reading the result in the cycle and outside it

The median-cycle reduction still requires an actual cycle panel with the given words. Minimal parity halves have dyadic sizes and can be realized by assigning prefix words on a dyadic Lucas cycle. The size threshold above is about general physical lists, not asserting that 24 equally sampled cycle sites arise from consecutive primes or that an actual prime collar has vanishing lower odd marks. The fifth mark alone cannot be replaced by exact cubic or quadratic reads: the parity-half board and the same-size antipodally balanced board have all proper odd moments equal and different deficits.

Three routes in the atlas: [odd-prime Frobenius erasure palette](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/frobenius-odd-prime-erasure-palette.md) charges new physical copies for a stable direction; [sign-free odd-modulus colors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-odd-modulus-sign-independent-colors.md) tests what survives forgotten comparisons; [the cycle's simplex matching gap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/lucas-cycle-cut-gap-simplex.md) separates the number of sites from independent low-bit width. Here the repeated marked columns are paired globally rather than promoting a locally invisible read to a new coordinate.
