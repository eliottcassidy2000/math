# Exact fair-gate survival with a limited read budget

[The boundary-spike cap law](https://github.com/eliottcassidy2000/math/blob/d3d68a35af1566ce2f42eb857d0e440905896986/research/hardy-gilbreath-boundary-spike-newton-charge.md) allows the binary height tail to use the whole gate word. Under fair independent initial gates, the leading exponential rate is 1/2 even if the tail is fixed. The polynomial factor, however, distinguishes the two information budgets exactly. The setting is a single initial left spike and a binary height background, not general height boards or prime gaps.

Let T be the horizon in double steps, M≥2 the cap, K=M−2<T, and let b be the length-T left Newton column of the gates. Let a be the column of the companion binary tail. The triangular Pascal map makes b uniform on {0,1}^T and allows every chosen a to be implemented by a binary tail. With initial endpoint M, the exact survival cost is
    Σ_j (a_j + 2(1−a_j)b_j).
If this total is ≤K, every partial sum also stays within budget so the rule remains in the nonbinary regime. If the cost exceeds K, the board has already cooled to binary at the first crossing. This formula comes directly from the two local maps: choosing a_j=1 spends one unit whatever the gate does; choosing zero spends zero or two.

## No lookahead

Write F(n,d)=Σ_(i=0..d) binom(n,i), with F(n,d)=0 for d<0. If a has s ones, the probability is 2^(−(T−s)) F(T−s,floor((K−s)/2)). Among s of the same parity, decreasing s by two cannot hurt. Indeed, with n=T−s and d=floor((K−s)/2), the scaled gain (after multiplying probabilities by 2^n) is [binom(n,d+1)−binom(n,d)]/4, nonnegative since T>K implies n≥2d+1. Hence compare only s=0 and s=1. Splitting off one fair bit shows s=0 is optimal for even K and s=1 for odd K. With δ=K mod 2, the optimum is exactly
    V(T,K)=2^(−(T−δ)) F(T−δ,(K−δ)/2).
For fixed K and growing T this is Θ_K(T^floor(K/2) 2^−T). By contrast, full lookahead achieves 2^−T F(T,K)=Θ_K(T^K 2^−T). The exponent is identical, but the powers can differ.

## q named Newton reads before placing the tail

Suppose q distinct Newton bits may be inspected before choosing the height tail. Later choices of which coordinates to read can depend on earlier answers, but no other gate information is available. Disclosed coordinates should be matched by the tail: this minimizes their costs separately. The observed charge J has Bin(q,1/2) law and the unread bits remain independent fair bits, even for adaptive choices of named coordinates. Thus the exact optimum is
    2^−q Σ_(j=0..q) binom(q,j) V(T−q,K−j).
Here V(n,k)=0 for k<0 and V(n,k)=1 for k≥n (choose all ones to guarantee cost n). This includes both endpoints q=0 and q=T. For fixed K and q/T bounded away from zero and one, already the j=K summand has order T^K 2^−T, so a positive fraction of named Newton reads restores the adaptive polynomial power. These reads are not interchangeable with direct reads of the physical initial gate bits.

The fixed-tail formula was independently checked with exact integers for every allowed tail weight, T≤100 and K<T (171,700 comparisons). This quantifies what named pre-observation buys without assuming independence about prime half-gaps.
