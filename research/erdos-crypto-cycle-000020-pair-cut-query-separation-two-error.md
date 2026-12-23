# Cycle 87/223 — sharp-scale fixed/adaptive separation on a named pair

The resource-separation motif of [note 000020](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000020-unconditional-pke/README.md) motivates the independent pure graph problem below. No public-key scheme or cryptographic security is analyzed.

## Pair-observation theorem
Fix a simple graph G on n named vertices. An unknown unordered pair {u,v} is given by its weight-two incidence vector. A linear query asks the XOR of membership in any chosen subset of vertices, i.e. whether the pair crosses that cut. Determine whether uv is an edge.

Writing L=ceil(log_2 n), every graph admits an adaptive decision tree of depth at most L+1. A fixed bank of at most 2L cuts suffices for every graph. Across all graphs the worst fixed minimum is 2log_2 n-O(1), while the worst adaptive minimum is log_2 n+O(1). Thus there is a factor-two leading-order separation in this restricted model, and almost all graphs have the fixed lower bound while the adaptive upper holds uniformly.

Adaptive construction: give vertices distinct L-bit labels. Query coordinate cuts in order until the first differing bit j. Earlier coordinates agree, but THEIR VALUES NEED NOT BE READ. At j the pair splits into a zero-side and one-side vertex. Read the later L-j bits of the zero-side vertex by asking only for those bits among the zero-side names. This identifies a tail but not the common prefix. Nonetheless for each possible common prefix p there is now at most one candidate zero-side vertex a_p. Define one final cut supported ONLY on the one-side vertices b for which a_(prefix b) exists and a_(prefix b)b is an edge. The answer is exactly target adjacency, because the true one-side endpoint shares that prefix. Total j+(L-j)+1=L+1 queries.

Fixed construction: embed the n labels into F_(2^L), give vertex x the 2L-bit label (x,x³). Distinct pair labels have distinct XOR sums: s=x+y!=0 and h=x³+y³=s³+xy s recover xy=(h+s³)/s and x,y as the unordered roots of Z²+sZ+xy. Thus fixed cuts recover the whole pair. This is the classical Sidon property in a binary vector space, used here solely for pair geometry.

Lower bounds: r fixed cuts assign at most 2^r labels independently to n vertices. Any graph realized by them is determined by a binary function of the pair-label XOR, so at most 2^(rn+2^r) graphs can be realized. Since there are 2^C(n,2) graphs, almost every graph needs r>=2log_2 n-O(1), e.g. r<=floor(2log_2 n)-2 fails a fraction tending to 1. For adaptive depth d, cuts modulo complementation give at most 2^(n−1) distinct choices at each internal node (on weight-two vectors). A padded full binary tree gives at most 2^[n 2^d−n+1] different functions. Thus worst d satisfies 2^d>=(n+1)/2−1/n, giving the claimed asymptotic lower. For n a power of two this already forces d>=L. These are unconditional finite counting bounds, not unrestricted computational lower bounds.

Exact adaptive decision-tree census by enumerating all cuts and memoizing remaining possible pairs: n2 all2 graphs constant; n3 all8 depths0:2,1:6; n4 all64 depths0:2,1:14,2:48; n5 all1024 depths0:2,1:30,2:800,3:192. At n6,7 sampled 256 each, max3; at n8 sampled40, all depth3. These checks do not prove the sharper L upper, which is not needed.

## Application: TWO lies on arbitrary Boolean linear reads

For any Boolean f on t unknown bits, allow at most two wrong binary linear read responses. Then
[
D_2(f)\le t+\lceil\log_2 t\rceil+6.
]
Read all t coordinates to get y. Let E be the error support in those reads; |E|<=2. A subsequent read of mask A, XORed with A·y, is a cut read of E, up to remaining lies. Ask the full-parity read three times. If majority is 1, E is either a singleton (at most one lie remains) or empty (two lies already spent); E cannot have size2. Read the sensitivity vector a_i=f(y) XOR f(y+e_i) three times, correcting parity by y, and use the majority to determine f(x). This uses at most t+6.

If parity majority is 0, E is empty or a pair. Begin the earlier label-coordinate cut reads, looking for the first reported 1. If none, E is empty (a pair has no remaining lies and cannot agree on all distinct label coordinates). On first reported 1 repeat that same read twice; only if BOTH confirmations are 1 can E be a pair, since faking three ones at this same cut with E empty exceeds two errors. If not confirmed, E empty and output f(y). Otherwise E has exactly two members and no lies remain. Continue the adaptive pair theorem on graph with edge function uv -> f(y+e_u+e_v); the original cut prefix is already correct. Count 3 parity reads, L+1 pair reads, 2 confirmations, giving t+L+6. For t=1 use the simpler repetition of the single bit.

Independent exhaustive/sampled Boolean tests: 405,312 two-error and one-error transcript cases, all functions on <=3 bits and deterministic samples on 4 and 5 bits, every input and the tested error-position pairs; all correct.

At the full-degree Collatz ballot horizons from [session 018](https://github.com/eliottcassidy2000/math/commit/f7967506207a0741f102a5fcf2262eecbdeaf0ca), [session 019](https://github.com/eliottcassidy2000/math/commit/55d6dd7e8edf6aec6e1b334c0975f40b83756081) gives D_0=t and the general correction lower D_2>=t+4. The present construction is t+ceil(log2 t)+6. Fixed-bank two-error recovery at these horizons needs a linear code of distance at least5 (opposite-output inputs exist for every nonzero translation, via no periods), which forces redundancy r satisfying 2^r>=1+(t+r)+C(t+r,2). Hence fixed redundancy >=2log_2 t-O(1), while adaptive redundancy <=log_2 t+O(1). No exact optimal two-lie adaptive depth is claimed.

## Three historical and peer roots
- [October two-extra-error coupled cube obstruction](https://github.com/eliottcassidy2000/math/commit/43a4e2254a8fcd0f1a4d7a8c7605c87428cbbe74): the residual pair has a joint graph, and one cannot replace it by two independent one-error tests.
- [THM-446 Sidon ladder and Erdős64 dyadic hard core](https://github.com/eliottcassidy2000/math/commit/22558469feb6736753c3ada9c92961c21c06acfd): the pair-fixed bank uses an actual Sidon graph over characteristic two.
- [October 7/21 binary append/reset and mirror clocks](https://github.com/eliottcassidy2000/math/commit/427adb74eebedb07f9aa9f8a8bb3b8d500c82662): the first differing label is enough to choose a named shore; equal prefix bits can be forgotten without losing the final adjacency determination.
- Peer [named Helly support orbit and physical tree sampling](https://github.com/eliottcassidy2000/math/commit/2e7c1553246edbaff522e44f1d0e0a5098d04d58) likewise retains actual pair membership; our upper avoids reconstructing the common prefix altogether.

The original Collatz problem and general communication/complexity conjectures remain open; these are exact-scale statements about a limited linear observer.
