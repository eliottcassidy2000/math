# The exact Erdős #52 echo has a two-row remainder

Use the [collision chart](https://github.com/eliottcassidy2000/math/blob/d93c8cb47640d5969f0c619669c85252a99fa86b/05-knowledge/results/hadamard_erdos52_critical_collision_clumps_20261211.md) for the translated interval `[N,N+H]` in the critical strip. Write `J=H-1, M=H+1`. For `0<=j<=J`, `0<=k<=floor((J-j)/2)`, set

    B(j,k) = floor((J-j)^2/4) - k(k+((J-j) mod 2)).
    birth = B(j,k)-j;  death = B(j,k)+1.

Let `D(s)` count deaths at s, and let `E(s)` count births at s in rows j=0,1 only. Counts are with multiplicity. If X is the labeled loss count, then at positive sites `N>=2`

    X(N)-X(N-1) = D(N+M)-D(N)+E(N).
    X(N) = sum_{N<s<=N+M} D(s) - sum_{s>N} E(s).

The first line holds for the formal chart as written and for actual losses wherever both translations lie in the no-triples strip. The second line holds for actual losses throughout that strip. This is an exact short product-window readout of the loss, with just two known quadratic rows subtracted. It does not require that different witnesses be independent, or that a switch site have multiplicity one.

Proof: the identity `B(j-2,k)=B(j,k)+H-j` matches each birth j>=2 at N with the death j-2 at N+M. Conversely a death at s>1 has B>0, so its row admits j+2 and k stays within the allowed range in that row: the maximal k in its current row gives B=0. Thus every relevant death is paired bijectively. Take a first difference of the two sums in the second formula; both sides vanish above all chart endpoints. This proves the exact readout.

## What remains at the echo notch

For any integer interval W of sites, any root of unity z with z^M=1, and a strip where the first line applies,

    sum_{N in W} [X(N)-X(N-1)] z^N
      - sum_{s in W+M} D(s) z^s + sum_{s in W} D(s) z^s
      = sum_{N in W} E(N) z^N.

The two death sums subtract only the net boundary flux: their common interior cancels. After subtracting it, the formerly dominant opposite-sign echo contributes nothing, but the remaining quadratic rows generally do not vanish.

For the full depth-c strip, fix an odd divisor q of M, or allow it to vary with q=o(H^(2/3)). Then the normalized residue distribution of E in that strip differs by o(1) in total variation from the equally weighted mixture

    1-U^2,   5/4-U^2  (mod q),   U uniform mod q.

Indeed each of the two rows has sqrt(c) H^(2/3)(1+o(1)) eligible k in a contiguous interval, and a run of length K is within O(q/K) of uniform modulo q. Complete the square using that 2 is invertible: the row-j polynomial has center (J-j)^2/4-j modulo q. Substituting J=-2 modulo q gives 1 and 5/4 (modular inverse). At q=2, when M is even, the square row has balanced parity and the pronic row is always odd, giving odd mass 3/4+o(1).

For a fixed odd prime q dividing M, the normalized Fourier value at any nonzero a modulo q is, up to o(1),

    G_q(-a)/q * (exp(2pi i a/q)+exp(2pi i a*(5/4 mod q)/q))/2,
    G_q(-a) = sum_{u mod q} exp(-2pi i a u^2/q).

It is nonzero: the Gauss sum has magnitude sqrt(q) by the invertible change (u,v)->(u-v,u+v), and two odd-order roots of unity cannot be opposite. The fixed-depth window version follows when L/H^(2/3)->infinity and L=o(H^(4/3)) with positive limiting depth x. Each row then has asymptotic L/(2 sqrt(x) H^(2/3)) eligible k; for varying q require q=o(L/H^(2/3)). Thus the bulk product-residue law and the smaller, flux-corrected quadratic law can be read separately from the same integer chart. These are not claims of Poisson statistics or of the general Erdős #52 conjecture.

Finite formal checks: summing the two identities at 95,183 positive sites for 4<=H<=105, and comparing both completed-square residue tables on 376 rows over odd divisors q of H+1, gives no mismatches. No asymptotic claim depends on these checks.
