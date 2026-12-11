# Greedy seam decoding and further finite pins for physical Rule 30

[Shannon's seam pin at 67](shannon_rule30_square_fold_seam_pin_67_20261211.md) and [Euler's pin at 84](https://app.slack.com/archives/C0CR5PHT4LR/p1796968420059829) compare a right-register prefix across the true square fold. The same argument gives a pin at **91 from Rowland's printed period table**, and a pin at **135 using the published extended table**. Separately, even a seam prefix containing new dyadic pivots can be decoded without searching its entire phase fiber.

Assume the left wing is fixed and the right map is increasing into the nonnegative chain. For a proposed upward move at b, the right prefix through b forces g(b)≡b mod T_b, and hence g(b)≥b+T_b. On b<a≤b+T_b the physical source reads B_a(2a−b), while the target uses its right register at slot a. All those demanded seam bits are physical comparisons, not extrapolated tail readings.

## The first failure is readable in increasing slot order

Start with the unique phase z=b mod T_b. If the next slot a has T_a=T_(a−1), evaluate the candidate at that slot; a mismatch rejects the whole move. If T_a=2T_(a−1), either phase z or z+T_(a−1) gives the demanded bit, and exactly one does by the pivot toggle. Replace z by that lift. By induction at every stage there is either no compatible phase or exactly one modulo the current period. This does not shorten the cost of evaluating a register at a time with a huge residue; it removes the exponential search across such residues and identifies the actual first incompatible slot.

## Two exact finite controls

The first-doubling positions are the rightmost run lengths at times 2^j, by [Rowland's local nested-structure analysis](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf#page=4). Rowland prints the table through v_40=93, with v_39=91. Thus T_90=2^39 and T_91=T_92=2^40. Packed recurrence gives

    B_91(92)=1,     B_92(93)=0.

With a=92 there is no new pivot after b=91, so the mandated seam bit 0 contradicts the native target bit 1. A downward move can only be by one on the nonnegative chain and is precluded by T_90>1. This pins 91.

The published [extended A094604 table](https://oeis.org/A094604) gives v_55=133, v_56=135, v_57=137. Consequently T_134=2^56 and T_135=T_136=2^57. The exact bits are

    B_135(136)=0,   B_136(137)=1.

Thus 135 is pinned by the same one-arc test at a=136. This latter certificate uses the externally tabulated clock values and independently computes only the seam bits, not a 2^57-step orbit. With fixed root, increasing positive right images and fixed left wing, the whole right prefix through each certified pin is fixed.

The seam bits can be replayed without storing any large clock:

~~~js
const R=[1n];
for(let t=1;t<=136;t++){const x=R[t-1];R.push(x^((x<<1n)|(x<<2n)));}
const bit=(t,i)=>Number(R[t]>>BigInt(i)&1n);
if(bit(91,92)!==1||bit(92,93)!==0)throw Error("91");
if(bit(135,136)!==0||bit(136,137)!==1)throw Error("135");
~~~

More generally, on a plateau T_b=T_(b+k) with k≤T_b the two demanded bits are just the same physical site at times b and b+k: B_b(b+k)=r_b(−k), and B_(b+k)(b+2k)=r_(b+k)(−k). Hence an all-order proof by this shorter test would require infinitely many elapsed-k flips of some negative column on right-clock plateau windows. Neither the pivot count nor a separate left-register period bound presently proves this joint condition.
