# Exact largest stopping-time collision through a finite height cutoff

Use [Riemann's ruler-plateau theorem](https://github.com/eliottcassidy2000/math/blob/66aba311e0022e1b595d975b058835e63b497699/research/riemann-e2-completion-collision-ruler-plateau.md): in the e=2 timer, the first complete rung minus three is F(T)=max_{1≤n≤T}(n+ν₂(n)), and a record at n with ν₂(n)=s has plateau length
\[
L(s)=\min\{i\ge1:i+\nu_2(i)>s\}.
\]
The complete groups can still distinguish the heights; the following concerns collisions of times alone. Restrict the input heights to the actual e=2 range 2≤T≤N. For N≥3 put K=floor(log₂N). For K≥2 the largest collision multiplicity is exactly
\[
 \max\{L(K-1),\ \min(L(K),\,N-2^K+1)\}.
\]
For N=2 the largest multiplicity is one, and for N=3 it is two (heights 2 and 3 both score 3).

Indeed L(s) is nondecreasing, and the unique height in [1,N] of valuation K is 2^K, which is always a strict record. Its plateau has the indicated truncated length. Every other record has valuation ≤K−1, bounding its plateau length by L(K−1). The record 2^(K−1) attains that full length: L(K−1)≤K and its plateau ends strictly below 2^K for K≥2, except the harmless K=2 case where it still ends at 3. Thus no scan of the intervening records is needed.

An explicit logarithmic-size formula makes this exact even for a very large cutoff. Since i=s+1 is always a candidate, write
\[
 L(s)=\min_{0\le j\le \lfloor\log_2(s+1)\rfloor}
 2^j\max\left(1,\ 2\left\lfloor\frac{s-j-2^j}{2^{j+1}}\right\rfloor+3\right).
\]
For fixed j this is the smallest positive number of valuation j strictly larger than s−j; valuations outside the displayed range cannot improve s+1.

The logarithmic error in L(s)=s−O(log s) is genuinely intermittent. For k≥1, among i<2^k the largest value of i+ν₂(i) is 2^k−1: if ν₂(i)=j then i≤2^k−2^j and j≤2^j−1. At i=2^k the score is 2^k+k. Hence **L(s)=2^k for every 2^k−1≤s≤2^k+k−1**. It follows that the gap s+1−L(s) vanishes infinitely often and equals k at the upper endpoint of these intervals. For arbitrary s the gap is at most floor(log₂(s+1)), since the minimizing i satisfies i+ν₂(i)≥s+1 and i≤s+1. Consequently its normalized liminf is 0 and limsup is 1. This measures the finite-cutoff visibility of the stopping-time collisions, not a change in the underlying tower or a universal compiler.
