# The Ferrers split line couples signs to exceptional counts

The earlier [split-line construction](https://github.com/eliottcassidy2000/math/blob/6674c84c4755d4d10b42a69d128f5bc8fa1a793e/research/eight-plane-det-cover-complete-saturation-by-splitting-test-line.md) and [independent endpoint switches](https://github.com/eliottcassidy2000/math/blob/057f72f47353e37912f879e81300d899dac39bfc/research/eight-plane-ferrers-independent-sign-switches-and-dual-witnesses.md) can be combined without dropping the exceptional read. A line probe has a full sheet-position word with twelve slots; the count chart is its Ferrers histogram in four labelled bins.

Let G={0,s_1,s_2,s_3} be the Klein four. For each of the twelve X zeros on Q in a distinct free G-orbit, independently choose the Y zero to be its translate by any element of G. A move by s_i can be made by the single-factor ratio in the coordinate adapted to s_i; the factors multiply and have norm one. All choices preserve the same norm on L, and the same generic extension argument applies to every word as the distinct-orbit and simplicity conditions are unchanged. Write c_g for the number of slots assigned to g; these counts can be arbitrary nonnegative integers of sum twelve.

At each of these slots the line passes through one mixed branch node. The relative sign g is intrinsic to the node: choose lifts on the X and Y branch normalizations, whose preimages on the squaring cover are unique on each branch at a cross node; their displacement in the G-torsor is g and is unchanged by a change of torsor origin. Thus the sums E_g of exceptional classes in each named cross-node type are parallel in the marked family. This does not require tracking individual nodes. The strict transform of the oriented line section meets each of its twelve A1 exceptions once: in the model w^2=uv with L on two smooth branches meeting transversely, the lift has u and v both of order one and hence crosses the exceptional conic transversely in the blowup. It meets no other exception, since the norm has only those simple zeros on L. Consequently the line pairs with E_g in c_g. It pairs with H in one, and with C_i^+ in b_i=(1+(-1)^{c_(s_i)})/2. The complementary lift has the same c but reverses all b bits; the assertions below concern the normalized lift w=D_X.

In the integral lattice spanned by the measurement vectors (h,b,c) of normalized line probes, the exact conditions are

    sum_g c_g = 12 h,
    b_i ≡ h−c_(s_i)  (mod 2), for i=1,2,3.

The all-unmoved probe provides the h generator. A single move of type i gives, relative to that baseline, the histogram difference e_i−e_0 and changes b_i by −1. Two moves of the same type in distinct slots give twice that histogram difference with no change in b. Subtracting twice the single move therefore gives 2e_i in the b bank. This explicitly spans every integral point subject to the displayed conditions. Within the rank-seven lattice cut out by the sum relation, the oriented line-bank index is exactly eight: its three parity equations are independent. This is an index of *test outputs*, not a new claim about the saturation of the ambient Hodge lattice or of a lattice obtained by adjoining the other lift. A choice of both lift orientations permits a simultaneous reversal and removes one independent parity restriction in the generated bank.

In Ferrers language, the retained datum is bin parity with named columns. Full norm forgets every slot. The ordinary number of moved zeros also forgets the exceptional type; e.g. two moves in one bin and one move in each of two bins have the same move count but different endpoint signs. But a full histogram retains more than is needed for endpoint signs: three parity bits suffice. There are exactly 4^12 assignment words for this fixed restriction and choice of four marks per slot, and all eight oriented endpoint reports occur. Their weights are not quite uniform, as the exact Fourier count below shows.

## Exact word enumerator (and boundary correction to uniformity)

The count is the coefficient of the report in (1+x_1+x_2+x_3)^12 in the group algebra x_i^2=1. It is not exactly uniform: at weight j a character contributes (4−2j)^12. For parity vector y,

    count(y) = (4^12 + 2^12[(−1)^y1+(−1)^y2+(−1)^y3+ (−1)^|y|]) / 8

Thus even Hamming weights m=0,2 have bracket 4,0, and odd m=1,3 have bracket 0,−4. The normalized bank can realize every report, but a uniformly sampled assignment word retains a small even-length bias. This probability model is about labelled zero moves, not about random geometric fibers.
