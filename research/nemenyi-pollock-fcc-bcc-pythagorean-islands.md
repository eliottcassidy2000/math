# The FCC Pythagorean seam and the BCC freeze in Pollock frames

The [Berggren/Petersen archive](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/research/moore-platonic-3-to-5-and-marked-pythagorean-ports.md) marks the three children by the three matchings of a tetrahedron. The [cubic score atlas](https://github.com/eliottcassidy2000/math/blob/eb0fbdc7e27af096923d28d6e2a6dd79ae274a95/research/nemenyi-tournament-score-parity-three-plus-one-cubic-lattices.md) distinguishes the rhombic-dodecahedral FCC translation plane from the truncated-octahedral BCC center shift. Here those two lattices arise directly from the four-index part of **both** Pollock problems. The new consequences are positive exact representation families and an obstruction to connecting their packets by the three marked Vieta moves. This is not a proof of either universal summand bound.

## 1. The two solids actually have two different index jobs

Let x_1,...,x_4 be integral indices (shifted up one for tetrahedral summands), put S=sum x_i, m=S/4 and define
```
u=x_1+x_2−x_3−x_4, v=x_1+x_3−x_2−x_4, w=x_1+x_4−x_2−x_3.
(A,B,C)=(u,v,w)/2.
```
The four indices are (S+u+v+w)/4 and its three versions with two of u,v,w negated. All are integral iff u,v,w≡S mod 2 and S+u+v+w≡0 mod 4. Let D₃={z∈Z³: sum z is even}. At fixed S the allowed companion lattice, before imposing positivity, is

| S mod 4 | lattice for (A,B,C) |
|---|---|
|0|D₃|
|2|(1,0,0)+D₃|
|1|(1/2,1/2,1/2)+D₃|
|3|(−1/2,−1/2,−1/2)+D₃|

The full union is D₃*=Z³∪(Z+1/2)³: pairing against e_i±e_j gives this dual description. Thus the rhombic dodecahedron (FCC Voronoi cell) describes translation **within a fixed S residue**, while the truncated octahedron (BCC Voronoi cell) describes the pooled index lattice. Each odd-S sheet contains no point of any coordinate plane. The Pythagorean seam below consequently cannot be lifted by simply moving its FCC origin to a body center. This also distinguishes the BCC site lattice from the separate truncated-octahedral score hull in the archive.

## 2. The missing nonintegral-center gate

The cubic expansion shows that both four-term totals at fixed S are affine functions of the same quantity m(A²+B²+C²)+ABC. Indeed the four deviations from m sum to 0, their squares sum to A²+B²+C², and their cubes sum to 3ABC. Hence the [older marked Vieta move](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/research/pollock-markov-tetrahedron-prime-centers-matching-composite-branching.md) still acts on the scaled coordinates as w′=−w−2uv/S and cyclically.

- For S odd, the move preserves the integer sheet iff S divides uv. If the division holds then uv/S and w are odd, so w′−w is divisible by 4 as required.
- If S=2s with s odd, put (u,v,w)=2(a,b,c). The move c′=−c−2ab/s preserves the sheet iff s divides ab; then c′−c is even.

These are arithmetic gates, not positivity guarantees. For positive x_i one has |u|,|v|,|w|≤S−4 by taking complementary pair sums. At S an odd prime, all three scaled coordinates are odd and nonzero with magnitude <S, so *no* Vieta move is integral. At S=2p with p an odd prime, |a|,|b|,|c|≤p−2; the only permitted moves fix a zero in the fixed pair and hence are just companion permutations. This differs from the degree-one matching possible on the integer-center sheet S=4p. No integer move graph at fixed S connects the sheets.

## 3. Pythagorean triples supply unboundedly many isolated positive packets

Let c>0 have a representation c²=a²+b², a,b>0, and choose a prime m>2c. On the FCC sheet S=4m take (A,B,C)=(2a,2b,0), giving the four indices m±a±b with all independent signs. They exceed 1 because a+b≤√2 c. For T_j=j(j+1)(j+2)/6 and O_j=j(2j²+1)/3 the two exact totals are

    sum T_(x_i−1) = 4 T_(m−1) + 2m c²,
    sum O_(x_i)   = 4 O_m     + 8m c².

Thus any fifth positive tetrahedral index or any three positive octahedral indices can be appended and held fixed, yielding exact families of five- and seven-term representations. Conversely, every zero-coordinate packet at these fixed four-term totals has a Pythagorean pair (possibly degenerate): the remaining coordinates satisfy A²+B²=4c², so both are even by reduction mod 4. Distinct unordered {|a|,|b|} give distinct unordered packets, since the maximum and minimum say a+b and the two middle values say |a−b|. The only potential nontrivial Vieta move changes C; it needs m|ab, impossible for 0<a,b<c<m. Thus these packets are isolated, not just in different regions of a real diagram but in the integral positive fixed-target, fixed-mean graph.

For a family with genuinely many distinct primitive triples, choose c to be a product of k distinct primes ≡1 mod 4. In the Gaussian integers write each of these primes q as π_q times its conjugate. In a primitive pair a+ib of norm c², both conjugate factors cannot divide the pair, or q would divide a and b. So each q contributes either π_q² or its conjugate square, independently; each of the resulting 2^k choices gives a primitive pair. Modulo units and conjugation there are exactly 2^(k−1) unordered positive primitive pairs. There are therefore at least that many isolated representations of one common target for each of the two Pollock counts, with the appended summands fixed. Infinitely many distinct primes ≡1 mod 4 and a prime m>2c suffice; this construction does not require factor recovery or a prime search bound.

For example c=65 and m=131: the primitive pairs (16,63) and (33,56) give shifted-to-ordinary tetrahedral index sets {51,83,177,209} and {41,107,153,219}. Both sum to 2,605,590 in tetrahedral units. Adding T_1 gives two isolated five-term packets for 2,605,591. Increasing each companion index by 1 yields the octahedral indices, whose four-term total is 10,422,884; append O_1,O_2,O_3 to obtain two seven-term packets for 10,422,910. Distinct positive indices within each example are available on both sides.

This pins down why a Pythagorean three-child recursion, or a local Vieta move on a solid, cannot by itself complete the proof: even when a target has many positive packets, some of its simplest exact packets cannot be connected within the fixed-mean chart. A coverage proof needs a move changing the mean or a separate argument that produces a suitable initial packet.

## 4. Changing the mean: the tetrahedral and octahedral problems split

For tetrahedral sums the sheet can change without changing even the four-term total. At c=5, m=13 the primitive triple (3,4,5) produces the shifted indices (6,12,14,20), with S=52 and four-term tetrahedral total 2106. Replacing the last pair by (17,18) preserves that total (both pairs contribute 1785), but now S=53 and the companion lies on the odd BCC sheet. Since 53 is prime, that new packet has no integral Vieta move at all by section 2. Appending T_1 holds the fifth summand fixed, making this an exact cross-sheet identity at target 2107.

For octahedral sums even an arbitrary mean-changing replacement cannot do this while the other three summands stay fixed: **O_x≡x (mod 4)**. In fact 3O_x−3x=2x(x²−1) is divisible by 4 for every x. So the four-term octahedral total pins S mod 4 and thus pins the sheet, independently of the choice of move. A Pollock construction carrying only four flexible octahedral slots must either stay on the corresponding sheet or change at least one of the three nominally fixed summands. The tetrahedral packet above gives an exact example where that restriction does not transfer.
