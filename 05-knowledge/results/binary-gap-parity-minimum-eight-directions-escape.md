# Eight active binary parity directions are sharp, and all extremizers escape

In the 81-point affine-polar graph Q(a,b,c,d)=ab+c²+d² over F₃, consider binary triangle-flat voltages modulo vertex gauge. For a nonsingular unoriented direction w call it **active** if the XOR of the six return-route bits is nonzero at some base point. This is the same readout as the [optimal ten-direction identification bank](https://github.com/eliottcassidy2000/math/blob/cbb5be740a1aa7a81b14044d5c7277d7f4f5cccb/05-knowledge/results/littlewood_erdos600_binary_parity_ten_direction_bank_20261212.md), but asks for the distance of the direction code rather than the minimum size of an injective bank.

**Finite theorem.** Every nonzero voltage class has at least eight active directions, sharply. There are exactly **2,790** classes with eight. Every one of them has at least **1,350** eligible base gaps, and admits **27 compatible insertion matchings**, hence at least N/3 simultaneous insertions in the double cover at cap two. This covers some voltages with exactly one-dimensional translation stabilizer, not just the [hyperplane-invariant chart](https://github.com/eliottcassidy2000/each-problem/blob/ce7a57fd1fae13ff62646ca6382a47ad8a0d5b82/erdos-600/binary-cover-translation-hyperplane-escape.md). A binary trap, if one exists, must be active on at least ten directions, since nine cannot occur.

## Direction code and equality cases

Pass to the forty conjugate pairs of nonzero translation characters over F₄. Gauge removal fixes the first active line coordinate to zero. For a directed singular step s of nonpreferred sign, the Fourier coefficient is c_s=χ_b(s)c_(-s); the direction w row is Σ_(s+t=w) (c_s+χ_b(s)c_t) over its six routes. These formulas follow from flatness on the singular line and reversal of the edge. The ten frequency pairs with dimension eight and the thirty with dimension five give the following per-frequency enumerators, counting projective nonzero words:
```
dimension 8:  8:30, 12:140, 16:675, 20:6300, 24:14700
dimension 5:  8:3, 10:10, 12:14, 14:24, 16:132, 18:134, 20:24
```
A global active direction is in the union of the supports of its nonzero frequency words; Fourier coefficients at different frequencies cannot cancel identically as functions of the starting vertex. So the per-frequency lower bound eight is global, and a minimum word plus its conjugate gives equality.

If a global word has only eight active directions, all nonzero frequency words have exactly that support. At a given frequency a minimum support permits just one projective word: two nonproportional words on it could be combined to cancel a coordinate, contradicting the minimum. The exact enumeration finds 330 minimum supports. Of these 300 belong to one frequency pair and 30 belong to three. In each three-pair case the three chosen representatives are linearly independent over F₃. Thus the class count is 300·(4−1)+30·(4³−1)=2,790.

For escape it suffices to test 510 representatives. Translation multiplies each nonzero amplitude by the independent value χ_b(t) in F₄^×, so it can normalize all selected modes simultaneously when their representatives are independent. The only remaining choice in a support is which frequencies are present: 300 single choices and 30·7 nonempty subsets. Their voltage functions are reconstructed by taking the F₄/F₂ trace, and their six route bits are then counted as integers, not just read mod two.

## Escape and packing

In a binary cover the two witness counts sum to six. An eligible gap has one count 1 or 2 (equivalently either count is nonzero mod 3), so taking that offset inserts a full matching between its two fibers. Across the 510 representatives the exact minimum count of eligible gaps is 1,350. This lower bound is on actual eligibility; it is not inferred from the number of nonzero parity readings.

For two base nonedges, endpoint intersection or at least three of the four possible cross adjacencies are the conflict criterion from [the compatible-matching lemma](https://github.com/eliottcassidy2000/math/blob/eec8a0a18f8c4d91acbecaa9d17bb452e73b5cb3/05-knowledge/results/littlewood_erdos600_two_compatible_ternary_insertions_20261212.md). Any pairwise compatible family charges each old edge at most once; it is a matching and creates no triangle with two new edges. The replay tries 24 fixed orderings of the base gaps, greedily keeping only eligible compatible gaps. Its minimum best output is 27 across all representatives. This proves a uniform packing lower bound, not optimality of 27. Translation carries every witnessed packing to the other amplitudes in the same class. A three-frequency word from the enumeration has stabilizer equal to the common annihilator of its three independent frequencies, a line, showing the extra geometric scope of this test.

[Standalone exact replay](https://github.com/eliottcassidy2000/math/blob/723775b50ca375ee62a4ec00d5dfed9b9ee1969e/research/replays/erdos600-binary-minimal-direction-support.js). No unrestricted binary or S₃ escape theorem is claimed.

## The next directional weight has a hole

The two projective enumerators above contain no individual weight nine, and the distinct weight-eight supports never have union of size nine or ten. The smallest pair-union size is 11. Thus any global active support of size at most nine must be one of the exact minimum supports, and nine is an impossible directional weight even outside the trap problem. This strengthens the necessary trap bound to at least ten active directions.

Append the following to the replay after the support census to verify the union statement:
```js
const supports=[...by.keys()].map(k=>k.split(",").map(Number));
const unions={};
for(let i=0;i<supports.length;i++)for(let j=0;j<i;j++){
 const w=new Set([...supports[i],...supports[j]]).size;
 unions[w]=(unions[w]||0)+1;
}
if(Math.min(...Object.keys(unions).map(Number))!==11)throw Error("union minimum");
console.log(unions); // 11:360, 12:9060, 13:5400, 14:26580, 15:7440, 16:5445
```

## Eight erased direction reads: exact loss profile

This support census sharpens the independently proved [seven-erasure margin](https://github.com/eliottcassidy2000/abstract-structures/blob/2b8692ded901dc4e5fe9027f78de9bca4818b3c3/erdos-600/binary-parity-direction-distance.md). Erasing exactly eight of the thirty full direction reads causes ambiguity if and only if the erasure mask is one of the 330 minimum supports. On 300 masks the invisible binary kernel has dimension two, and on the other 30 it has dimension six, by the one- or three-frequency classification. For a uniformly chosen mask the exact ambiguity probability is 330/binom(30,8). There is no output dependence in the kernel dimension because the readout is linear. This is a whole-direction erasure claim, not a claim about eight individual base gaps.
