# Entire cyclic Pascal inverse: probe bases, prices, and exact erasure distance

[Euler's inverse for the binary cyclic cut 68](https://github.com/eliottcassidy2000/abstract-structures/commit/7c11a4ddcc006e4d2fbc2435005048de1e21c4ed) separates the first sheet from four relative marks. The same decomposition is exact at **every depth and every prime**, with arbitrary coordinate prices, duplicate addresses, and adversarial errors in the extra probes. The full cyclic output row is assumed exact.

Let x have cyclic length N over F_p, let S be unit shift, and observe (S−I)^k x. Set e=p^v_p(N), q=min(k,e). The uncertainty code has dimension q: multiplication by (S−I)^k on F_p[S]/(S^N−1) has nullity deg gcd((S−I)^k,S^N−1)=q. Since the kernel stabilizes at k=e, a difference sequence in that kernel satisfies Δ^q x=0. The integer Newton identity gives the kernel sequences

    x_i = Σ_(j<q) u_j binom(i,j) mod p.

They are periodic modulo the smallest p-power ≥q by Lucas, which divides N; the first q Newton evaluations are unit triangular, so all coefficient choices really occur. Denote their full address code on any p-power period ≥q by C_q. For q=0 reconstruction needs no extra probes.

## Radix criterion for arbitrary coordinates and costs

Split a p-power address period as pP, and q=aP+b, 0≤b<P. An address is u+Pv, 0≤u<P, 0≤v<p. Lucas writes its value as

    Σ_(j<a) A_j(u) binom(v,j) + B(u) binom(v,a),

where each lower coefficient function A_j is arbitrary on the P base positions and B belongs to the smaller Newton code C_b. When b=0 omit B, including the case a=p. Each base position must have at least a distinct read sheets. Once it has a+1 distinct sheets it determines B(u), by ordinary one-digit interpolation; with exactly a sheets one may still adjust the lower coefficients to any prospective value of B(u). Therefore a probe set determines the whole kernel iff it has at least a sheets everywhere and the upgraded positions u (having at least a+1 sheets) determine C_b. Physical addresses with the same residue in the smallest period are duplicates for this noiseless test.

In a minimum-size bank of q probes there are exactly b upgraded positions and no unused extra sheets. Thus its base positions always satisfy the recursion: choose a basis of C_b, pick a+1 sheets on that basis, and choose a sheets elsewhere. With arbitrary nonnegative probe prices, for each sheet retain the cheapest physical representative. Use the a lowest sheet costs in each base group as the fixed pricing floor; the extra cost to upgrade u is precisely the (a+1)st sheet cost. Recurse on C_b with these upgrade prices to obtain the exact cheapest determining bank. If any required group or lower basis is infeasible because a probe is unavailable, this recursion reports infeasibility (take absent costs as infinite). This extends the one-extra-pair-per-phase test even when phases have unequal prices.

For example for binary k=68 and 128|N, a=1, P=64, b=4. At period 128, the number of all noiseless minimum banks is 2^60·16^4: one of 16 groups in each of four phases gets both sheets, and every other group chooses either sheet. Repeated physical periods contribute a multiplicative (N/128)^68 to the labelled minimum banks. The older 16^4 count is precisely the restricted case with the untouched first sheet already specified.

## Exact minimum distance of any multiset of probes

Duplicate addresses now matter. Write w_(u,v) for the number of physical reads at a sheet (or any nonnegative weight when asking for weighted Hamming cost); let cost_j(u) be the sum of all sheet weights except the j highest ones. On a fixed u, a nonzero polynomial of degree <a can be zero at a−1 chosen sheets and no more. If B(u)≠0, its polynomial has exact degree a and can be zero at any a chosen sheets while keeping the required leading coefficient. Positivity of the count does not need all weights to be nonzero. Therefore the minimum nonzero weight of the restricted C_q, measuring distinct input vectors even if they collide on the read set, is

    min( min_u cost_(a−1)(u)    if a>0,
         dist(C_b on base u with weights cost_a(u))    if b>0 ).

An absent term is +∞. To prove it, first take B=0: a nonzero word can be isolated in one base group since its lower coefficients are independent of other groups. If B≠0, exactly the indicated cost is paid at every base where it is nonzero, by choosing the a most expensive roots there; all other groups can be zero. The recursive weighted distance gives the exact minimum over possible B. Thus rank loss appears as distance zero, and for integer multiplicities the same distance decides arbitrary coordinate erasures and read errors: t erasures are repairable when distance>t; s errors are repairable when distance>2s. These concern only the extra probes, not corruption of the supplied Pascal output.

## Cut 68: an exact robust probe budget

If 128|N, let w_(u,0),w_(u,1) be the two physical read counts above u mod 64. The formula specializes to

    dist = min( min_u (w_(u,0)+w_(u,1)),
                min_(r mod 4) Σ_(u≡r) min(w_(u,0),w_(u,1)) ).

For t≥1 adversarial read erasures, the exact required number is **64(t+1)** whenever t+1≤2(N/128), and otherwise it is impossible. Indeed every group needs t+1 reads by the first term; take exactly that many per group, balanced across the two sheets. There are N/128 physical coordinates per sheet, and the second term is then 16 floor((t+1)/2)≥t+1. For t=0 the minimum is instead 68 by the noiseless recursion. If 128 does not divide N, the code is just e-periodic and the exact condition is t+1 physical reads in each of its e residue classes. This exact budget reveals the distinction between one opposite-sheet mark for a noiseless bit and a safety margin at every base address when even one probe may disappear.

In the robust case there is also an exact labelled-bank count. Put m=N/128, r=t+1≥2 and
```
P_(m,r)(z) = Σ_(max(0,r−m)≤j≤min(m,r))
                binom(m,j) binom(m,r−j) z^min(j,r−j).
```
Each base group in a minimum bank has exactly r physical probes. Its split is counted by P; its contribution toward the relative-sheet distance is min(j,r−j). There are 16 groups in each phase and four independent phases. Hence the number of minimum robust banks is (Σ_(s≥r)[z^s] P_(m,r)(z)^16)^4. For one erasure and m=1 this is 1 (read the entire period). For m>1 it distinguishes the many ways of filling the same base address with repeated physical coordinates from the choices that actually protect its phase increment.

The weighted min-distance recursion was also checked directly against all nonzero words in 22 small binary, ternary and quinary cases with nonuniform probe multiplicities.
