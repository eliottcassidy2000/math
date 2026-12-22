# Exact asymptotic entropy of the nested Gilbreath erasure checksum

For the nested coloring in the [correlated-source storage result](https://github.com/eliottcassidy2000/math/blob/95b0322eb391810090460d29e276b132fa688f5f/research/hadamard-gilbreath-1440-joint-erasure-optimal-average.md), let m windows have independent uniform switch words. Let T be the number of triangle coordinates, so T is Binomial(m,3/4), and set r=3/2. Conditional on T=t the nested label J is uniform on the integers 1 through R_t=2^m r^t. The minimum possible entropy of the checksum, among all proper colorings, is

    H(J) = m[1/4 + (3/4) log2 3] + (1/2) log2 m
           + (1/2) log2(3 pi e / 8) - (3 log2 3 - 2) + o(1).

This identifies the constant hidden by the earlier O(1) entropy estimate. It is not a claim that the integer-length Huffman redundancy converges or vanishes.

## The index bands forget nothing about the count

Let B=0 for J<=R_0 and B=b for R_(b-1)<J<=R_b when b>=1. Given B, J is uniform in that band independently of T. For b>=1 and t>=b,

    P(B=b | T=t) = (1-1/r) r^(b-t),

while P(B=0 | T=t)=r^(-t). Thus if L is independent of T with P(L=k)=(1/3)(2/3)^k, then the joint law of (T,B) is exactly that of (T,max(0,T-L)). This is also an exact finite formula for the count readout on any prior for T. The clipped residual K=T-B has the law of min(T,L).

## Why its conditional entropy approaches the geometric constant

With U=T-L (without clipping), the joint law (L,U) is within o(1) total variation of the independent joint law (L,T). In fact an integer shift by k changes a unimodal binomial law in total variation by at most k times its largest atom: the one-step bound is an equality by telescoping its two monotone slopes, and then use the triangle inequality. Averaging over L gives at most 2 times the largest binomial atom, O(m^(-1/2)). Clipping changes (L,U) into (K,B) only on L>T, an event of probability E[(2/3)^(T+1)]=(2/3)(3/4)^m. Therefore (K,B) is asymptotically independent in this specific sense, even though B's alphabet grows with m.

For clarity, this total-variation statement also implies H(K|B)->H(L). Truncate the first coordinate to {0,...,a} plus one overflow symbol. For a fixed a, conditional entropy on this finite alphabet is continuous uniformly in the size of the conditioning alphabet: couple the two joint distributions with mismatch probability equal to total variation and condition on the mismatch flag. Then remove the truncation. The conditional entropy cost of resolving the overflow for K is bounded by its probability times the entropy of the geometric distribution of mean two, because P(K>=a+k | K>=a)<= (2/3)^k by independence of T,L and the geometric memoryless law. The same bound holds for L. Both costs tend to zero uniformly as a tends to infinity. Since T is determined by (K,B), H(T|J)=H(T|B)=H(K|B). The geometric entropy is H(L)=log2(3)+2 log2(3/2)=3 log2(3)-2.

Now H(J)=H(J|T)+H(T)-H(T|J). The first term is E[log2 R_T], and Stirling's binomial entropy asymptotic supplies H(T)=(1/2)log2(2 pi e m·3/16)+o(1). Substituting proves the formula. The nested coloring's majorization from the cited result makes this an optimum over all checksum partitions, not just a computation within one code. For a binary prefix code, this entropy and this entropy plus one still sandwich the optimal expected length. None of these statements asserts prime occurrence.
