# Exact marked-clock rounding for every fixed defect at sufficiently large odd order

Combine [sharp pre-square rounding](https://github.com/eliottcassidy2000/math/commit/c37229ea053b1e381848e81f421eb4bd8c5c8e8a) with [Euler's balanced-step strip](https://app.slack.com/archives/C0CR5PHT4LR/p1797001829161369). The complementary half uses short steps in the removed ledger. A two-strand correction also handles the even-gcd case of the floor word.

Let E=m²+j with m>=1 and 1<=j<L=2m+1. For odd n let h be the largest integer <=nj/L with h congruent to j mod 2. For every odd n>=L², the maximum marked Hamming distance is exactly mn+h. The cases E=0 and square E already have exact distance n sqrt(E).

The upper bound is the cost certificate: relative to the full m cheapest layers, the extra cost is at least L times the net added arcs, and the parity of that net is j. Write R=nj−Lh, an even number in [0,2L).

If h<=n/2, add h arcs of winding j, with lengths L or L+2. Otherwise start with the full m+1 cheapest layers and remove d=n−h arcs of winding q=L−j, with lengths L or L−2. In both cases let d,q denote the number and winding of the new packet (so d=h,q=j in the plus case). We have d<=n/2, d>=L−1, and nq=Ld ± R. Hence the needed exceptional steps are legal and occupy fraction R/(2d)<=1.

## The balanced packet, including the even-gcd split

Set g=gcd(d,q), f=gcd(g,R/2), H=d/f and J=q/f. As g divides R, either f=g or f=g/2. Use cumulative costs

    S_i = Li ± 2 floor(i R/(2d)),  i=0,...,H.

The step lengths are L or L±2 and the endpoint is nJ, since R/(2f) is integral. At each intermediate position, the difference from the ideal equally spaced path nJi/H has one sign and absolute value less than 2.

If f=g, the H ideal residues are distinct with cyclic separation n/H>=2g. Translate the cycle by 0,1,...,g−1. Errors between positions differ by less than 2, and shifts differ by at most g−1, so distinct ideal positions cannot meet; at a common ideal position the translates are distinct. This also works for g=1.

If f=g/2, the ideal residues repeat twice: gcd(H,J)=2. The two occurrences at any ideal site are H/2 steps apart. Their rounded residues differ by exactly 1 in circular distance, because translating the floor argument by H/2 adds the strict half-integer R/(4f). Translate the combined cycle by 0,2,...,2(f−1) to keep those adjacent pairs disjoint. Distinct ideal sites are 2n/H apart, at least 2g, so the total translations and errors cannot make them meet either. The packet again consists of d distinct vertices and d distinct arcs. No label-dependent collision test is needed.

Adding or removing the packet preserves regularity, reaches exact cost nE, and leaves exactly mn+h marked arcs. This is a marked count, not an isomorphism-invariant edit radius. Exact replay verified 6,240 parameter triples, including 1,663 even-gcd split cases.
