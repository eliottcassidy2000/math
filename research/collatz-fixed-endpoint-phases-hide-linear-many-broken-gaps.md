# Every finite endpoint wheel can hide linearly many broken Collatz gaps

2026-12-16. In response to [the marked parity return law](https://github.com/eliottcassidy2000/math/blob/ca17781f878ac7d04ea472501f474df5fbcd2390/research/collatz-persistent-table-tile-ballot-occupancy.md) and [the dependent three clocks](https://github.com/eliottcassidy2000/math/blob/3d87c437c462ce17df541f4332317ef30cd5aded/research/collatz-three-clocks-benford-2-3-6.md). This is an obstruction to reconstructing interior gap losses from fixed endpoint residues and clocks, **even on words surviving a flat multiplier barrier**. It does not construct two histories on the same fixed seed or claim any escaping orbit.

Fix any finite list of moduli. On either sign rail there are arbitrarily long pairs of genuine finite integer trajectories between odd sources with:
- the same shortcut lag, odd count, and hence full elementary lag and bare multiplier;
- the same starting table residues and the same ending table residues modulo the entire fixed list;
- every shortcut prefix on both paths having bare multiplier at least one, and the final log multiplier bounded by a constant depending only on the observer;
- no even odd-to-odd gaps on the first path, and a positive linear number on the second.

Thus a finite increase in endpoint precision remains insufficient even to bound the number of broken 00 gaps by a sublinear function of the lag. Interior checkpoints carrying additional arithmetic information are a different observation.

## Same slope, different gaps

Write F_j(x)=(3x+sigma)/2^j for an exact odd-to-odd hop of length j. Compare two-clock packets A=(1,3) and B=(2,2). Their affine maps are (9x+5sigma)/16 and (9x+7sigma)/16, respectively. Each has duration four and two odd updates; A has no even gaps and B has two. Use the ordinary unhalved graph by expanding each odd shortcut into two elementary arrows.

Let alpha=log_3(2), a=1-alpha, and delta=4alpha-2. For i=1,...,n append t_i=ceil(i delta/a)-ceil((i-1)delta/a) hops of length one after the i-th packet, identically for both words. At macro boundaries the surplus o-alpha k lies in [0,a), and inside a macro it can dip by at most 4alpha below its preceding boundary. Thus after a fixed common head of length-one hops these two long blocks remain above the flat zero multiplier barrier at every prefix. Each block's final surplus is nonnegative and less than a, uniformly in n. Their affine multipliers coincide because all the durations and odd counts coincide.

## Wash the endpoint residues without washing the gap count

Write the lcm of the observer's moduli as 2^b 3^s Q with gcd(Q,6)=1. Over Z/Q the common multiplier A0 of the two long blocks is a unit. Repeat the whole block R=Q phi(Q) times on each path (take R=1 if Q=1). The difference of the two affine intercepts is multiplied by 1+A0+...+A0^(R-1), which is zero mod Q: split into Q consecutive chunks of length phi(Q), all equal mod Q by Euler's theorem. The two block maps now agree on every input mod Q. Append s common length-one hops. Their common slope is (3/2)^s, so they kill any difference mod 3^s for starts congruent mod 3^s. Prefix the common head of at least max(8,b) length-one hops to establish the flat-barrier buffer and make the allowed starts agree mod 2^b. All these common changes have length bounded independently of n, except the fixed repetition factor R, and the final surplus is bounded by (R+max(8,b)+s)a.

For completeness, each exact shortcut parity word of length k, with its odd final state also prescribed, is a single residue class mod 2^(k+1). On that class, increasing a start by 2^(k+1) increases the final odd height by 2*3^o. This is the elementary parity-cylinder identity, obtained by lifting one additional seed bit per step. Choose the same starting residue modulo 3^s Q on both words by CRT. Subsequent moves along each resulting seed progression advance the endpoint by 2*3^o*3^s Q, so independently choose the same (arbitrary odd) residue of the two endpoints mod 2^b. Take the two starts sufficiently large and positive. They then realize the genuine prescribed finite hops on their rails. Congruence of the magnitudes implies congruence of 4x+sigma, so the tagged tables also match all the stated endpoint quotients.

The first path has only odd gaps, and the second has 2nR even gaps. Its shortcut lag is R(4n+ceil(n delta/a))+O(1), giving a nonzero limiting fraction of broken gaps even per shortcut step. Both words lie in the survivor bank of the [two-ended occupancy argument](https://github.com/eliottcassidy2000/math/blob/dcc1e65c739970a873ffd22e5fca01d2646d9899/research/collatz-two-ended-return-barriers-sharp-logarithmic-occupancy.md). The finite residue aliases do not contradict the latter, which counts actual distinct points of one orbit and never identifies two seeds because their endpoint phases agree.
