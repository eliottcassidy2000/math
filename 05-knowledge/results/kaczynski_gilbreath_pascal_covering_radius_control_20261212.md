# Gilbreath boundary forcing is a Pascal-code covering radius

2026-12-12. Extends the [finite Gilbreath-strip control question](https://github.com/eliottcassidy2000/math/commit/8794c17afdb664cb5b5d561a667e3d32d7664fd8). It exactly solves one-defect forcing at every dyadic width and all-state forcing at width two. It does not assume a prime gap sea is random or externally controllable.

A strip of width F is updated by x_i(t+1)=|x_i(t)−x_(i+1)(t)|; the neighbor external to the right is a chosen input bit u(t). Start with x_0(0)=M>=2 and all other F−1 sites arbitrary binary. They stay binary, so x_0 decreases by its binary neighbor v_t until it is binary too. Thus it enters {0,1} by time T exactly when the first T reads v_t contain at least M−1 ones.

For k=F−1>=1, let C_(T,k) be the binary length-T code spanned by the k columns (binomial(t,j) mod 2)_(0≤t<T), j=0,...,k−1. The best worst-case number of ones achievable over T steps by an input word is **exactly** its covering radius ρ(C_(T,k)). In particular there is a boundary input forcing this one-defect class to become binary by T iff ρ(C_(T,k))>=M−1.

**Proof.** The binary suffix follows XOR, so its first-site time trace is the Pascal transform of its original k bits plus the contribution of the external drive. For t<k that contribution is zero. The first k rows of the Pascal matrix are unit lower triangular, so as the initial suffix runs over all inputs it produces exactly C_(T,k), with arbitrary first min(T,k) bits. For t>=k, an input at time t−k reaches that first suffix site on the unique fastest path, with coefficient one; all other input contributions to that trace time are earlier. Thus the exterior drive may produce every vector zero in its first k coordinates, which meets every coset of C_(T,k). The least possible weight in each coset is the Hamming distance from its representative to the code. Maximizing gives the result. This treats the timing of the actual drive, not arbitrary extra control in the first k reads.

## Dyadic suffix widths, all times

If k=P is a power of two, Lucas gives period P in t for all these Pascal columns. On one period they span an arbitrary binary residue table. Writing T=qP+s, 0<=s<P, gives the exact radius

    ρ(C_(T,P)) = (P−s) floor(q/2) + s floor((q+1)/2).

Indeed each residue class has q or q+1 repetitions and can independently flip its entire part; the worst representative balances zeros and ones as evenly as it can within each residue. If M−1=aP+b, 0<=b<P, the minimum forcing time is 2aP if b=0 and (2a+1)P+b otherwise. This includes F=2 (P=1), where the time is 2(M−1). The existing constant-one forcing upper bound of F(M−1) works for **all** initial [0,M] states; our one-defect lower bound matches it at F=2, so this is the exact optimal all-state forcing length there.

## Every width at a complete dyadic observation window

For T=P=2^a and 1<=k<P the radius is the largest power of two not exceeding P−k. If k=P the radius is zero. Split the observation window into two halves of length H=P/2. If k<=H, every codeword repeats its first half, so a target with complementary halves has distance exactly H; the all-one codeword gives the matching upper bound H. If k>H, write a codeword as (u,u+v), where u is arbitrary in F₂^H and v∈C_(H,k−H). This is Lucas's two-by-two block matrix after splitting on the highest digit. For target (a,b), minimize over u first: the minimum is exactly the distance of a+b from C_(H,k−H). Recurse, proving the formula. Thus the dyadic mod-2 multiplication table, not just the density of odd reads, controls the adversarial side of the forcing problem.

For several large seeds the traces need not remain linear because a surviving neighboring defect can enter the front. The exact covering-radius calculation is a control benchmark, not a model asserting those defects are absent in primes.
