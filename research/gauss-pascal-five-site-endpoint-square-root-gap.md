# Both five-site endpoint branches have a uniform square-root gap

For odd base q=2h+1, write Δ=4h/3−s for the deficit of a non-reflected five-site antidiagonal tie. If its bounded odd digit is at an endpoint, then Δ≥c√q for all sufficiently large q, with absolute c>0. No hypothesis on the factors of q is needed. This raises the [endpoint cubic-root exponent](pascal-five-site-endpoint-cubic-edge-gap.md) from 1/3 to 1/2. For Euler's [varying-cofactor result](euler-pascal-five-site-largest-prime-gap.md), any possible obstruction below the square-root scale is therefore wholly central, even on smooth bases.

## Proof

Assume a sequence of endpoint ties with |Δ|=o(√q); the known O(1) overshoot bound permits this absolute value. Use the [marked profile estimates](euler-pascal-five-site-capacity-rigidity-profiles.md) and the endpoint sign/reversal transfer of the cubic-root note, which changes the deficit by at most one. Thus we may use its positive-endpoint coordinates (a,−b,c,−d,e), a=1, with

    P=q/6, b=P+B, d=3P+D, e=3P+E,
    c=P+C, C=B+D−E−1.

All offsets are in (1/6)Z, nonzero by q odd, and M=1+max(|B|,|C|,|D|,|E|)=o(√P). The trace numerator is P³L₃+P²L₂+PL₁+L₀, with L₃=54B−6E−78 and L₀=4BCDE. Initially L_j=O(M^(4−j)), so division by P³ and bounded denominators force L₃=0 for large P. Consequently E=9B−13 and C=D−8B+12.

Here the order bookkeeping improves. The exact coefficients now satisfy

    L₂ = 108B²−972B+1176+80D,
    L₁ = 26D²+(144B²−440B+334)D
          −864B³+2538B²−1866B,
    L₀ = 4B(D−8B+12)D(9B−13).

In particular L₁=O(M(M+B²)) and L₀=O(M²(1+B²)). (The cubic term BD² before substitution cancels.) From L₂=−L₁/P−L₀/P² we have L₂=o(M+B²). The explicit L₂ then forces B²=O(M): the quadratic term cannot dominate both the linear term in B and the term 80D. Feeding this new bound back into the exact trace gives L₂=O(M²/P+M³/P²)=o(1). Bounded denominators now force L₂=0 as well. Thus D=−(108B²−972B+1176)/80.

If B is bounded along a subsequence, the offset tuple has finitely many possibilities, and PL₁+L₀=0 cannot hold for unbounded P since L₀≠0. Otherwise take |B|→∞. Substituting D, the leading terms of L₁ and L₀ are −(29403/200)B⁴ and (6561/100)B⁶, respectively. Hence P=−L₀/L₁=Θ(B²), while |D|=Θ(B²), contradicting M=o(√P). This proves the uniform square-root lower bound.

The useful move was not to discard the next coefficient when the largest one vanished. Replacing the canceled offset inside the whole polynomial exposes a weighted relation B²=O(M), which then makes the second coefficient discrete at the same scale. In the [named-slot gluing dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), the exact ledger is what allows a coarse read to sharpen the remaining reads. This addresses the formal Pascal carry problem, not prime adjacency or Gilbreath's conjecture.
