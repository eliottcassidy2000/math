# Exact deficit for a full partition of equal disjoint mixed splits

Extends [the ten-transition triple-split result](https://github.com/eliottcassidy2000/math/blob/e125b2bb0aa0d21973bb72634d7549c2db828008/research/gilbreath-ten-transition-first-three-split-threshold.md). This concerns the latent interval observer, not actual prime gaps.

## Statement

Let odd k,l >=3, u=kl, T=u+1. Use the degree-optimal bank model of [the two-cut quadrant bound](https://github.com/eliottcassidy2000/math/blob/2c0cabae13e9c0b9dd7c58184462339ede4012c9/research/gilbreath-sharp-transition-split-recovery-two-cut-quadrants.md): all ordinary transition pairs have one purchased contact, ground–ordinary pairs two; each ordinary row purchases R=M−δ neutral contacts, ground purchases b=R−u+1 physical lifts, at most two per neutral site; M=K−T, d=K−δ=T+R. Assume k distinct failing mixed cuts whose ordinary shores partition all u rows into blocks of l. Define

    A=(u−l+1)(l−1)+1.
    B=A−u+1.
    δ_min=(k−1)A+ceil(B/2).

This is the exact minimum deficit in this subclass, even requiring all isolating cuts to pass. Equality forces R=A, K=T+δ_min+A, zero neutral crossing purchases in each of the k cuts, exactly A neutral sites in each single-bit block, and ceil(B/2) sites in the all-zero region. Every ordinary row purchases its entire block; ground uses B lifts in the all-zero region. This is a rigidity statement conditional on full disjoint equal-size partition, not exclusion of overlapping splits or unequal sizes.

## Proof

All k fixed transition crossing bills are (u−l+2)l=T+A−1. Each mixed failure therefore has at most R−A neutral crossing purchases; R≥A.

Mark each neutral site with its k cut membership vector. Write z_i for the number of sites of type e_i and w=M−sum z_i. Each of the l ordinary rows in block i can buy at most z_i contacts without crossing any cut, and therefore contributes at least (R−z_i)_+ to the sum of crossing bills. Ground can buy at most 2w lifts free of all cuts. Since l≥3 and l x_+≥2x,

    sum of crossing bills
      >= l sum_i (R−z_i)_+ + b−2w
      >= 2(kR−M+w)+b−2w
       = (2k−1)R−2δ−u+1.

The available sum is at most k(R−A). Thus

    2δ >= (k−1)R+kA−u+1
        >= (2k−1)A−u+1.

A and B are odd, so taking the integer ceiling produces δ_min. At equality, increasing R by even one would require 2δ to increase by at least k−1≥2, though the ceiling slack is only one. Hence R=A and every crossing bill is zero. Each e_i region requires at least A sites; the zero region requires ceil(B/2). Those disjoint minima sum to M exactly, forcing all other regions empty.

For attainment, order the circle g,P1,Y1,X,P2,Y2,...,Pk,Yk, with each P_i of l consecutive ordinary transitions, each Y_i of A private neutral sites, and X of ceil(B/2) ground-only sites. All ordinary rows buy Y_i in their own block and ground buys two lifts per X site except one single lift. Each P_i∪Y_i is a failing interval of bill d−1. For an ordinary isolating cut, every adjacent neutral site contributes a nonnegative change from the bare row: a Y_j site has l contacts and at most one to the row (increment >=l−2), X has only ground contacts. For a ground isolating cut the adjacent neutral gaps contain no X, so their increments are nonnegative. All bare isolating cuts weigh d. Taking complements covers the opposite orientation. This proves attainment and rigidity.

## Exact interval replay

Nine fixtures were checked by integer cut updates, including all cyclic intervals with one transition or its complement, and all length-l ordinary-transition shores excluding ground. At the displayed fixtures there were exactly k failing intervals of the tested mixed size; the theorem does not need a classification of other mixed sizes.

|k|l|A|B|δ|K|d|isolating min|failed named l-splits|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|3|3|15|7|34|59|25|25|3|
|3|5|45|31|106|167|61|61|3|
|3|7|91|71|218|331|113|113|3|
|5|3|27|13|115|158|43|43|5|
|5|5|85|61|371|482|111|111|5|
|5|7|175|141|771|982|211|211|5|
|7|3|39|19|244|305|61|61|7|
|7|5|125|91|796|957|161|161|7|
|7|7|259|211|1660|1969|309|309|7|

Replay: construct the stated order and weighted graph with no neutral-neutral edges. For each cyclic starting site start with empty S and bill zero; append each next site v, updating bill by deg(v)−2 sum_{w in S}weight(v,w). Inspect intervals of lengths 1 through K−1. This uses exact integer additions only.

## Cross-topic mechanisms

- [March S28 ordered Hamilton-path moment partitions](https://github.com/eliottcassidy2000/math/commit/38b465337b9b8c338e918c6d250599d6152c5275): disjoint vertex groups support a product of independent path counts. Here disjoint *marked* neutral types instead force a sum budget, with no independence of unrelated cuts assumed.
- [June S699 signed runner gauge versus frame](https://github.com/eliottcassidy2000/math/commit/3e5b809197c1e6e5e3711f1ca1238873feb4a4a2): a per-runner sign gauge preserves the norm while translating the reference runner changes the problem. Analogously fixing ground orients every cut simultaneously; independently complementing opposite shores would erase the common zero type and invalidate the ground charge.
- [Reflection-voltage fixed flags](https://github.com/eliottcassidy2000/math/commit/8ff295fcaf6ebbbe1edf03dbdea371f4ea8ef9f2): the folded metagraph retains individual reflected flags and sheet signs; the quotient multiplicity alone loses the pairing. Here the two physical ground lifts cannot be merged into a binary purchased site without changing the threshold.
- [Heraclitus's disjoint-cycle rank/prime price](https://github.com/eliottcassidy2000/absolute-shtuka/blob/243e9e64974fff1a43f4a20ce9e99a256808d346/research/heraclitus-project03-seven-cycle-sharp-third-depth-and-prime-price.md): simultaneous independent cycle resources have a shared physical budget; the same disjointness principle here yields an additive sharp mark price, not a determinant or actual-prime identity.

Next: overlapping or unequal opposite shores; separate necessary conditions for actual consecutive primes. The original Gilbreath conjecture remains open.

## Sharp maximum over a fixed cyclic layout (Euler's immediate extension)

Extend [Euler's sharp 40-bank census](https://github.com/eliottcassidy2000/math/blob/08b71b21afe9da7abb31d22aae0f03215b7dcb34/research/euler-gilbreath-59-mark-triple-correction-sharp-census.md). Put X=(B+1)/2. At the threshold the maximum number of banks of the specified full-disjoint equal-split kind passing isolating tests on one fixed layout is

    2X * binom(X+k−2,k−2).

The ordered transition blocks are forced by cutting at ground. Write c_i for total internal neutrals of block i, a_i=A−c_i, and g_0,...,g_k for exterior gaps. If some a_i<0 there is no bank. For each residual vector r_j≥0, sum r_j=X, the left extensions satisfy x_1=g_0−r_0, x_(i+1)=g_i−r_i−a_i+x_i, with 0≤x_i≤a_i and g_k−a_k+x_k=r_k. This follows from the disjoint zero-cost intervals: left and right extensions must be contiguous, and any leftovers lie between them. Exactly one physical ground lift is omitted, so no leftover site can be adjacent to ground: its isolating prefix would need both lifts omitted. Thus r_0=r_k=0. The k−1 remaining coordinates have binom(X+k−2,k−2) compositions, each giving at most one bank before choosing the omitted lift, of which there are 2X choices. All ordinary isolating tests pass and the ground-adjacent gaps consist only of private sites.

To attain the bound set every a_i=X and every exterior gap g_j=X (internal c_i=A−X≥0, arbitrarily distributed among the l−1 interior gaps). Then x_i=X−sum_{j<i}r_j always lies in [0,X], and x_k=0 as required by the last gap. Every composition is feasible, each of its 2X omissions valid. For (k,l)=(3,3), this recovers 40; for (5,3), it gives 14*binom(10,3)=1680; for (3,5), it gives 32*17=544. These counts pertain to the specified subclass only, not all possible mixed-cut intersections.
