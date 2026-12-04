# The 39 flag is the chess opening, not just its material total

With the conventional [pawn/minor/rook/queen point values](https://www.chess.com/article/view/chess-piece-value) \(1,3,5,9\), each color has inventory \(1^8\,3^4\,5^2\,9^1\), with the king outside material scoring. This note gives an exact positional identification, not a claim that chess evaluation is material alone or that the numbers are forced by chess rules. It builds on [the genus-two flag](../fifteen_flag_39_and_joint_marks_20261204/README.md) and [the four-direction board rank 39](../chess_four_line_rank39_knight_probes_20261204/README.md).

## 1. Opening squares are the flag

Label the files a through h by \(0,\ldots,7\) as three-bit words. The two white starting ranks form \(\mathbb F_2^4\), with rank bit \(\epsilon\). Choose e1 (file 4, rank bit 0) as the origin, so the vector of file i is \(i\operatorname{xor}4\) in the back rank. The nested subspaces are:

* \(U_1\): king plus queen, since d1 is the nonzero vector 7.
* \(U_2\): king, queen, and the two rooks. Their file labels \(4,3,0,7\) XOR to zero, so they form an affine plane, linear after shifting origin.
* \(U_3\): the full back rank.
* \(U_4\): the full two-rank starting block.

The successive nonzero differences are queen, two rooks, four minor pieces, eight pawns, exactly the four weighted layers of the 39 flag. With an adapted choice of basis, pair the first vector with the fourth, and the second with the third, to make \(U_2\) isotropic and \(U_3=U_1^\perp\). This gives an explicit identification with the previous symplectic flag, but the chess material geometry alone does not specify a unique symplectic form on it. Knight and bishop are different types in the same weight-three layer.

For v in the back-rank space, the shear \(x\mapsto x+\epsilon(x)v\) fixes the back rank and acts on the pawn row by all eight XOR translations. Thus the pawn squares can be the four-vertex tiling addresses, with the standard \(8\times8\) grid indexing two such three-bit addresses. This shear is an address operation, not a legal chess move or a claim that it preserves a chosen symplectic form.

In the whole \(8\times8\) binary board, the occupied initial ranks have labels \(0,1,6,7\), the two-dimensional span of 1 and 6. The 32 occupied squares therefore form a 5-dimensional flat in the six address bits (the empty central 32 are its other coset). The two colors are two parallel 4-flats, and XOR by 7 in the rank coordinate swaps them, preserving files and corresponding material. This is the exact 5D gluing interpretation, not an assertion about later positions.

## 2. Exactly 192 of the 960 Chess960 starts admit the same material flag

The only new condition is that the quartet consisting of king, queen and rooks is an affine 2-plane, equivalently the XOR of its four file labels is zero. In \(\mathbb F_2^3\) there are 14 affine planes, of which exactly two are parity planes. Those two leave all four complementary files of one parity and cannot accommodate opposite-color bishops. Each of the 12 remaining planes has 2 files of each parity in its complement. Choose the queen in any of the four quartet files, then the king is forced to be between the two rooks on the other three quartet files. Choose one bishop in each parity among the complement (2×2), leaving the two knights forced. Thus \(12\cdot4\cdot4=192\) valid starts. Every Chess960 position still has material 39; only one fifth have this spatial flag. [FIDE Chess960 rules](https://old.fide.com/fide/handbook.html?id=208&view=article)

An exact finer census: with \(d\) the quartet XOR, d=0 has 192 starts; each nonzero even d has 128; each odd d has 96. There are 70 four-subsets, 14 planes of XOR zero, and eight of each nonzero XOR (GL(3,2) is transitive on nonzero targets). XOR of all files is zero, so the complementary four files have the same d. If d is odd they have 1 and 3 of the two parities; if d is even nonzero they must have 2 and 2 (the only all-one-parity quartets are planes). Multiply the bishop choices by four queen choices. Checks: \(192+3\cdot128+4\cdot96=960\).

## 3. Piece value is an exact two-bit joint measurement

On each occupied non-king site, let b denote the minor/queen bit and c the rook/queen bit. Then
\[
w(b,c)=1+2b+4c+2bc .
\]
The mixed difference \(w(1,1)-w(1,0)-w(0,1)+w(0,0)\) is 2. For an opening color, count 15 occupied cells, 5 b sites, 3 c sites, and 1 site carrying both, giving \(15+10+12+2=39\). A material readout therefore cannot be recovered from the two separate bit counts alone. This uses equal minor weights; to reconstruct actual legal moves one must retain the bishop-versus-knight bit, side to move, king, and other rule state.

The four-direction ghost gives an exact failure even if all rank/file/diagonal sums are known separately on both bitplanes. Take the support of \(D=(x-1)(y-1)(x-y)(xy-1)\), eight cells with four positive and four negative coefficients. Put b on the positive cells in one board and on the negative cells in the second; give the same occupancy of all eight, and put c on exactly one positive cell in both. All line sums of b agree as integers because their difference is D. All other marginal data agree too. Yet the intersection drops from 1 to 0, so the point sum changes from 22 to 20. Padding by seven identical occupied cells, with one additional b site and two additional c sites, disjoint, yields totals **39 and 37**. This is a test of the encoding, not a pair of positions claimed reachable in actual play. It explains exactly how marginal chessboard scans can lose the decisive bit even when the arithmetic looks complete.
