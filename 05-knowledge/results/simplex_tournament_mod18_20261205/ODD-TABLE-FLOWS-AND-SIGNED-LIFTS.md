# Odd table compression, binary count flow, and the missing signed history

Related [one-eighth wedge and spectra](../ramanujan_collatz_eighth_wedge_20261130/README.md), [the central 2×2 Collatz chart](../chanpak_collatz_norm_clock_20261115/TABLES.md), [the signed wheel carry](TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md), and [the older octonion/Bott board obstruction](../nine_tilings_knight_62_clifford_20261204/README.md).

## 1. One eighth is independent of prime versus composite; the unit part can fold further

For modulus m=2h+1, write each nonzero index in ±{1,…,h}. Independent signs on the inputs and transposition recover every nonzero cell from 1≤a≤b≤h; the output sign is the product of the two input signs. The h(h+1)/2=(m²−1)/8 stored cells include some zero products when m is composite. The zeros on the axes are prescribed. This uses sign and symmetry metadata and is not an information-theoretic lower bound. The earlier map from wedge (a,b) to chord (a−1,b+1) is exactly the free tiling triangle for order h+2.

There is a stronger reduction on the **unit** part if inversion is also given. Let G=(Z/m)^×. Represent multiplication as xyz=1 with z the inverse of the output. Permute the three positions, invert all three, and multiply any two by −1. The sign operations form a group of order 4 acting freely on unit triples, with quotient the triples of product one in U=G/{±1}. The remaining action is S3×C2. Put g=|U| and t_j=|U[j]|. The exact number of orbit representatives is
(g²+6g+2t_3+t_2²+2)/12 .
For the six permutations the fixed-point totals are g², three times g, twice t_3. For their six composites with inversion they are t_2², three times g, twice 1. (For minus a 3-cycle, an element would have to be both 2- and 3-torsion.) Burnside gives the formula, even when the action is not faithful. Its leading size for prime tables is about (m−1)²/48, with the recorded coordinates, sign and inverse convention. It does not claim a bound for unknown unlabeled tables.

For any cell x,y of a composite table, set g_x=gcd(x,m), m_1=m/g_x, g_y=gcd(y,m_1), m_2=m_1/g_y. Then
xy mod m = g_x g_y [(x/g_x)(y/g_y) mod m_2].
The two reduced factors are units modulo m_2; if m_2=1 the answer is zero. Thus signs and inverse symmetries on unit strata combine with literal valuation stripping to reconstruct the composite. By CRT one can instead use the tables of units of the maximal prime powers and reduce their answers to any smaller powers when needed. This extra reduction knows factorization; it is not an intrinsic tournament symmetry.

For 19 versus 27 the unit groups are both cyclic of order 18 with 2 a generator and −1=2^9. The unit fold has exactly **12** representatives for each. Even the whole unit data with these marks fails to detect the distinction “prime versus composite.” The all-residue action detects it immediately.

## 2. Multiplication is two different operations on flows

Use columns indexed by residues, with basis vectors e_x. Let S e_x=e_(x+1), M_a e_x=e_(ax), and R e_x=e_(−x). For each input x the movement may be read as removing one unit from its old site and placing it at the new site. On a mass vector, the arriving mass at y is the sum over all input preimages; a nonunit merges them.

Ordinary matrix composition and **columnwise circular convolution** star implement different scalar operations:
M_(ab)=M_a M_b,
M_(a+b)=M_a star M_b,
M_(a−b)=M_a star (R M_b).
The last two hold because δ_u*δ_v=δ_(u+v) at each common input, not because one adds matrix weights. Thus binary recursion a=2b+ε is a doubling of addresses by M_2 followed by a per-input translated placement of εx. A flow on a whole board distinguishes reusing the same source from independently resampling the middle. The affine operators S^b M_a give the semidirect law (a,b)·(c,d)=(ac,b+ad).

Let d=gcd(a,m). Each output in the image receives exactly d inputs, so rank M_a=m/d over every field. M_aᵀM_a has all-ones blocks for the d-element fibres; M_a M_aᵀ=d times the diagonal projection onto the image. For odd m the fibres have odd sizes, so mod two this last projection still sees the image; at an even collapse it can vanish despite nonzero rank. Exactly d labels are necessary and sufficient to make the transfer injective on its support: record a fibre position along with the output. This is how a lost address becomes an explicit extra register.

## 3. The actual 5↔7 signed cycle links 19 and 27

For m=4x+ε the central four cells have values x and 3x+ε, each twice. This follows since the two central indices are negatives and their same-sign products are 4⁻¹ modulo m. The characters (−1/m), (2/m) give ε and x-parity. This **varying table label** is not a fixed odd-modulus dynamical state; if a word is fixed, an odd table can check its affine effect but cannot supply the integer halving choice.

In particular 19=4·5−1 and 27=4·7−1 show the same sign and parity marks, and their unit tables can be identified as above. Nevertheless they are the two distinct integer arcs of one genuine signed cycle:
5→14→7 and 7→20→10→5.
The first odd-to-odd arrow divides once; the second divides twice. On the common modulus 19·27=513, the full two-odd return is x↦(9x−5)/8, with actual fixed point 5. Its one-hot rank is 57 on the first repeat and 19 from the second onward, since gcd(9,513)=9 and gcd(81,513)=27. On the two factors this is an invertible affine motion on 19 and a collapsing 27-sheet on 27. An exact integer return can coexist with collapse of almost every modular input.

## 4. A shortest mixed-sign history collision, with 2^k positive realizations

Use E(x)=x/2 on evens and F_ε(x)=(3x+ε)/2 on odds, with the word read left to right. The two words
+-E   and   -E+
have the identical full affine effect B(x)=(9x+1)/8, and even the **same legal cylinder x=7 mod 8**. At 7 their intermediate paths are respectively 7→11→16→8 and 7→10→5→8. There is no shorter collision as formal affine maps: the slope records the odd count, a single odd letter gives a signed power of two encoding its position, and two odd letters in length two give four distinct carries ±5,±1.

Since B(x)+1=(9/8)(x+1), starting at 8^k−1 allows k consecutive blocks, independently choosing either word in each. This gives **2^k distinct positive signed histories from 8^k−1 to 9^k−1**. All have the same affine map, odd-modulus matrices, and starting legality cylinder modulo 8^k. Other words are not being counted. A sidecar that reconstructs the chosen sequence among these needs at least k bits. For a fixed sign and prescribed total length there is a useful opposite result: the carry determines the parity word. Its lowest 2-valuation gives the first odd position, and subtracting its signed 3^(o−1)·2^j term and continuing recovers all remaining odd positions. The loss is a feature of allowing the signed moves to vary, not a defect of the classical fixed-sign code. See [Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf) for the broader parity-vector setting.

## 5. What the signed lift sees, and what Bott periodicity really constrains

On r binary coordinates take J=[[0,−1],[1,0]], Z=diag(1,−1), and
E_i = Z^(⊗(i−1)) ⊗ J ⊗ I^(⊗(r−i)).
These are actual signed permutation matrices: E_i²=−I and E_i E_j=−E_j E_i. Modulo two they are just independent bit flips and commute. On the eight four-vertex tilings (r=3), E_1 E_2 E_3 reduces to the ordinary complement flip. Over the reals it is an involution with + and − eigenspaces of dimension four; over F2 those two signs coincide and (P+I)²=0 with rank(P+I)=4. The difference is not seen by an unsigned 8×8 grid.

A concrete readout for the above collision is to tag the two odd signs by anticommuting E_1,E_2 and tag E by identity. The two histories land on opposite signed sheets, because their odd signs occur in opposite order. For k blocks that fixed register remembers the parity of which block was chosen, not all k bits. Thus it sees a difference that the exact unsigned affine map misses without pretending to be a lossless decoder of arbitrary histories.

The [Atiyah–Bott–Shapiro Clifford periodicity](https://www.maths.ed.ac.uk/~v1ranick/papers/abs.pdf) is a statement about these **real signed anticommuting modules**: adding eight negative-square generators tensors the algebra with M_16(R). It is not a period in odd table sizes or Collatz trajectories. An actual odd-dimensional real table cannot even host one square root of −I (take determinants). A signed-generator construction must add a sheet or change the carrier; merely thinning an unsigned multiplication table does not confer Bott periodicity.
