# Sharp positive margin at the four-label dyadic seam

The [exact zero-language proof](https://github.com/eliottcassidy2000/math/blob/e915bf231cf9c5942b243a721bf99d82848d2654/research/erdos-omission-four-label-exactly-balanced-dyadic-seams.md) uses an oriented row (u,v,w) and the signed read g=(2,-3,2). Here we quantify the distance from that zero set in the same coordinates. Let M=|2u-3v+2w|/(u+v+w) on nonempty rows. If L is the number of repeat/switch letters, equivalently minimal seam depth m=L+2, then for L>=3 the least *positive* M is

    3 r / (5+6 r),  r=(2/3)^(L-2).

Its unique word begins at (c,b)=(0,1) and is B A^(L-2) B. Thus exact balance is sparse, but its normalized test has no constant positive separation. The gap is not the geometric distance in seam address and M is not claimed to be a metric on the full reflected laws.

## Proof

Divide the starting rows by 4, obtaining U=(1,0,0), D=(0,1,1), V=(0,1,0). The updates are A(u,v,w)=(4u,6v,v) and B(u,v,w)=(v,4(u+w),4u). Use the invariant region of the linked proof: t=u/v in [0,3/2], s=w/v in [0,1], and t+s>=1/6. Before entry the only possibilities are the U and V rays. In that region, an A never turns positive t to zero and a B always turns t positive.

First consider a terminal A^j B with j>=1 maximal, and write k=L-j-1 for the length preceding that run. If the row immediately before A^j B has t>0 and v>0, set x=(2/3)^j t. At the input to the last B, the ratios are x and 1/6, so the margin is 4x/(5/3+8x), strictly increasing in x. A predecessor with t=0 and v>0 gives zero; a predecessor on the U ray gives margin 1/2. At k=0 there is no positive finite t. At k=1 the only positive finite t after a B is 1/4, from D B. At k=2 the minimum over positive t after a B is 1/4; at k=3 it is 1/8, obtained by applying the two recurrences to U,D,V. Both exceed (1/4)(2/3)^(k-1). At k>=4 any such B from within the invariant region sends t to 1/[4(t+s)]>=1/10, again strictly larger than (1/4)(2/3)^(k-1). A B outside that region cannot produce positive finite t. Therefore the unique best word of this type is D B A^(L-2) B.

For the other suffixes, a terminal A from inside the region has margin (16-8t)/(7+4t)>=4/13; from the two rays it gives 2 or 16/7. For a terminal B run of length h=2,3,4,5 after A inside the region (or after A applied to the V ray), evaluate |B^h g| as a signed linear form on (t,1,1/6) and divide by the corresponding row sum. It has constant sign, so the ratio reaches its minimum at t=0 or 3/2. These minima are at least 4/23. For audit the columns B^h g and B^h 1 are:
```
h   g column           1 column
2   -40,-4,8           20,8,4
3   16,-40,-16         48,20,32
4   -224,16,-160       208,48,80
5   -576,-224,64       512,208,192
6   -640,-576,-896     1600,512,832
```
At h>=6, absorb the first h-6 steps into the incoming row; the two h=6 columns give margin >=2/5 for every nonnegative row. B runs without a repeat in the region enter it at D=(0,1,1) up to scale unless they started there; the first six successive D B^h margins are 1/2,2,1/3,14/13,9/8,2/5. This includes runs starting at V or U outside the region by skipping their initial pure rays, as well as A repeats on the U ray. Outside rays themselves have margins 2 or 3. All these bounds strictly beat the candidate for L>=5. Direct enumeration of the 3*2^L words at L=3,4 gives respectively 2/9 and 4/23 with the same unique winner. At L=0,1,2 the minima instead are 1/2,1/2,1/3.

## Transfer test

The late run is a *quantitative* memory effect: a nonzero unmatched coordinate survives while its share of the packet shrinks by 2/3 per repeat. In the [marked Gilbreath atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-first-odd-height-beyond-the-direction-bit.md), an entire direction word can hide the higher bit even for consecutive primes. A shared direction language would therefore not, by itself, transplant this margin proof. A useful test would exhibit a marked integer comparison packet for prime gaps whose nonzero unresolved coordinate retains a lower bound in *absolute* scale under repeats; that is not supplied by the present stochastic carry model. No Erdős or Gilbreath conjecture is resolved here.

## All fixed ranks, not just the nearest miss

Simultaneous [middle-coordinate analysis](https://github.com/eliottcassidy2000/math/blob/b9cada8995c95b1a149f7222ce1cca1d53c3307c/research/shannon-erdos-omission-sharp-near-balance-dyadic-gap.md) finds the same first address and the runner-up under a related normalization. The suffix reduction gives the whole low-margin spectrum with multiplicity. Compare positive margins to the threshold 4 y/(5/3+8 y), with y=R (2/3)^(L-1) and R fixed. Once L is large enough that the threshold is below 4/23, all passing words must have a terminal repeat run followed by a single switch. Every possible initial word P of length k>=1 ending in B, with positive finite t(P), contributes exactly one candidate P A^(L-k-1) B. Its score passes iff

    tau(P) = (3/2)^k t(P) <= R.

This is independent of L, and t(P)>=1/10 bounds k by log_(3/2)(10R); taking L at least two greater than that bound ensures every qualifying prefix fits. Multiplicities are those of the marked prefixes, not those of distinct scores. In particular, the number N(R) of these limiting low-score addresses grows as

    N(R) = Theta(R^(log(2)/log(3/2)))  as R -> infinity.

For the upper bound count at most 3*2^k prefixes at each possible length. For the lower bound, among length-k prefixes choose marked start D and first letter B, fix the last letter B, and leave the middle k-2 letters free. All stay positive in the invariant region, hence t<=3/2, and all qualify when (3/2)^(k+1)<=R. Choose the largest such k. This is a counting law for increasingly generous normalized-score tolerances, not the geometric tube law for the set of exactly balanced seam locations.
