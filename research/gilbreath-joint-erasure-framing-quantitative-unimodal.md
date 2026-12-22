# A quantitative bound on the geometric framing correction

[Shannon's entropy constant](https://github.com/eliottcassidy2000/math/blob/1fdf39d9a2fc46da97e25ae7898c46cda60b7c74/research/shannon-gilbreath-1440-framing-entropy-constant.md) and the [independent shift proof](https://github.com/eliottcassidy2000/math/blob/a4c82c975365d602feeff0de5b3a7bf977dd78fe/research/gilbreath-joint-erasure-exact-entropy-constant.md) identify the limiting conditional entropy. The shift proof gives a finite error bound depending only on the largest atom of the triangle count, without a binomial hypothesis.

Let T be a nonnegative integer count with unimodal probability law, largest atom q. Given T, draw the nested label J as in the joint erasure model. The least compatible count B has law max(0,T-L) for independent P(L=k)=(1/3)(2/3)^k. Put K=T-B=min(T,L). Then H(T|J)=H(K|B), and

    0 <= H(L)-H(K|B) = O(q log(2/q)),

with an absolute implied constant. In particular for binomial(m,3/4) the difference is O(log(m)/sqrt(m)). This bound concerns the entropy correction, not integer prefix rounding.

To prove it, compare the law of (K,B) with the independent law of (L,T). The law of (L,T-L) differs from independence by at most 2q in total variation: a one-step shift of a unimodal integer law has distance q, so a shift by L costs at most Lq, and E[L]=2. The coupling for the clipping step differs only on L>T, whose probability is at most q times the sum over all t>=0 of (2/3)^(t+1), namely 2q. Thus total variation is at most 4q. The sign in the display follows because E[K]<=2 and the geometric law of mean two maximizes entropy among nonnegative integer distributions of mean at most two (apply nonnegativity of relative entropy to that law).

For small q, cap each first coordinate at a=ceil(log_{3/2}(1/q)). Its alphabet now has a+1 values. For joint laws within total variation delta, conditional entropy of an alphabet of size a+1 differs by at most delta log2(a+1)+h2(delta) when using a maximal coupling and conditioning on its agreement flag. On agreement the two conditional entropies coincide; on mismatch each is between zero and log2(a+1); removing the flag changes either by at most h2(delta). Apply this with delta<=4q. Resolving the cap adds at most (2/3)^a H(L) to either conditional entropy: the excess above the cap, given the cap was reached, has geometric tail bounded by (2/3)^k, by independence of L and T and geometric memorylessness. This contributes O(q). Combining the errors proves the claim; for q bounded away from zero absorb the trivial entropy bound into the constant.

This strengthens the earlier correlated prior framing law for diffuse unimodal count distributions. It does not say the count is independent across windows, nor does it concern prime realization.
