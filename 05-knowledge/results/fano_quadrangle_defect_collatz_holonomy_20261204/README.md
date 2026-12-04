# A Fano defect at 9, and the two signs of Collatz holonomy

This extends the [arithmetic Fano system](../three_arithmetic_fano_quadrangles_20261204/README.md), the [nine cube-digit attractors](../decimal_cube_divisor_alphabet_collatz_independence_20261204/README.md), the [43 basin arrows](../collatz_cube_basin_43_transitions_and_reset_20261204/README.md), and the [square-sum curvature charts](../square_sum_curvature_torsion_triangle_partitions_20261204/README.md). The finite Fano holonomy is not the same quantity as a real Collatz angle defect.

## 1. The fourth four-set has a specific, repairable defect

Write P={2,3,5,7}, U={1,3,7,9}, Q={4,5,3,9}. Their three membership bits label the seven points of F2³ minus zero:

    label  1    2    3    4    5    7    9
    bits  010  100  111  001  101  110  011

In the Fano plane a quadrangle is a four-set with no line; it is equivalently a four-set with XOR zero. Indeed the complement of a quadrangle is a line, and the XOR of all seven nonzero vectors is zero. Conversely a triple of XOR zero is a line, and a four-set of XOR zero cannot contain one (its fourth vector would have to be zero).

The new packet R={9,4,2,5} is not a fourth quadrangle in this same chart. It is the Fano line {2,4,5} and the outside point 9, so its XOR is exactly the label of 9. Its intersections with P,U,Q have sizes 2,1,3, respectively. Removing any point x on the line and adding x XOR 9 yields the three possible one-point repairs. Removing 9 itself would require adding zero, which is not a Fano point. The repairs and their ordinary decimal cube reports are

| packet | XOR | cube sum | eventual cube basin |
|---|---|---:|---:|
| R = 2459 | 9 | 926 | 371 |
| 3459 (2→3) | 0 | 945 | 153 |
| 1259 (4→1) | 0 | 863 | 371 |
| 2479 (5→7) | 0 | 1144 | cycle (55,250,133) |

The three repaired cube sums have residues 0,−1,+1 mod 9. Thus reducing modulo 3 gives three different basins, while the geometric repair 4→1 retains the original basin. The three repairs are exactly the quadrangles through 9 other than U: each keeps two points of the line, while U is disjoint from it. The norm of the finite defect, the exact digit sum, and the final digit attractor are three different reports.

For a literal finite holonomy model give letter v the half-period translation πv in the flat torus (R/2πZ)^3. The circuit through the packet lifts to a closed phase circuit iff the XOR is zero. The R circuit returns shifted by π(0,1,1); adding the indicated two-letter translation cancels it. Equivalently let the Fano line triples generate relations in the F2 space with seven point generators: the boundary map sends each generator to its vector. The line triples span its four-dimensional kernel (for example {1,2,7},{2,4,5},{1,4,9},{2,3,9} are independent). This encodes the same obstruction as a boundary test. It is a flat phase holonomy, not a real curvature or a Collatz descent.

## 2. The real angle clock is an exact length defect

Use T_e(n)=n/2 on evens and (3n+e)/2 on odds, for e=+1 or −1. Each branch extends to an isometry of the upper half-plane z→az+b with a=1/2 or 3/2 (and b=0 or e/2). The branches preserve infinity. A finite parity word of length k with r odd steps therefore has affine multiplier a=3^r/2^k. The signed height change in log hyperbolic height is log(a); its negative, Δ=k log 2−r log 3, is a real defect. On the boundary circle use the real phase log_2(n) mod 1: an even step adds no phase and an odd step adds log_2(3)+log_2(1+e/(3n)) mod 1. On a genuine positive cycle the winding-count identity is

    Δ = Σ over odd times j of log(1+e/(3 n_j)).

This follows by multiplying the actual ratios n_(j+1)/n_j, and not just the affine slopes. Consequently if the cycle has minimum M and r>0 then on the plus sheet 0<Δ<r/(3M), and on the minus sheet −r/(3M−1)<Δ<0. These bounds follow from log(1+x)<x and −log(1−x)<x/(1−x). In particular the same parity word cannot close positively on both sheets. This is a necessary cycle test, not an exclusion of all cycles or divergent paths.

For a finite plus word let a_j=3^(odd steps before j)/2^j. Exact affine composition gives
`T^k(n)=a_k[n+(1/3)Σ_(j odd) a_j^(−1)]`.
Thus a word with Δ>0 descends exactly when n exceeds Σ_(j odd) a_j^(−1)/[3(exp(Δ)−1)], for integers realizing that word. This sharp threshold shows where the Archimedean scale enters. Two words with the same total angle/height defect can have different thresholds because their intermediate heights differ.

## 3. The full closure of actual digit-basin-decorated edges

Let B(n) denote the basin of n for ordinary digit cubing and let B be the nine-label set, given discrete topology. Place the actual positive Collatz edges inside the compact decorated space X=Z_2 × B:
`((n,B(n)),(T_+(n),B(T_+(n))))`.
The closure has an exact description: over each x→T_+(x) in Z_2 include precisely the edges between labels allowed by the branch and their mod-3 residues. That is the full 25-even and 18-odd incidence rule at every possible 2-adic address of the appropriate parity. The necessity is continuity of T_+ and the mod-3 basin rule. To prove sufficiency it is enough to lift every allowed edge inside every specified cylinder n modulo 2^k.

In the earlier carry-free proof write n=2m or 2m+1. Fix m≡s mod 2^(k−1) in order to realize the chosen address, and write m=s+10^L N with 2^(k−1)|10^L and 3s+2<10^L. Then the low block cannot interfere with any higher block: C(n) and C(T(n)) are the earlier high-block reports plus the appropriate fixed suffix reports. For even edges the two suffix reports have the same required factor-2 relation modulo 3; for odd edges the target suffix report is 2 modulo 3. Thus the shifted target pair has precisely the needed lattice congruences. Choose large decimal shifts of the desired periodic representatives as the two exact outputs; their ratio can stay in the same fixed interior cone as before. The bounded residue correction and nonnegative high-block counts from the [43-arrow proof](../collatz_cube_basin_43_transitions_and_reset_20261204/README.md) then apply. The witnesses can be made arbitrarily large while realizing both basin reports and the complete finite 2-adic address. This proves the claimed closure without assuming there is one integer realizing an entire infinite sequence of such decorated edges.

## 4. A compact-topology no-go theorem

By the [Bernstein–Lagarias conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13), the parity itinerary identifies T_+ on Z_2 with the full one-sided binary shift. In the eight decorated shelves with nonzero residue mod 3, every source neighborhood can reach any target state in the *closed* graph: prescribe the source's finite parity prefix, then append one odd step (which takes any nonzero shelf to residue 2), and if needed an even step (which takes it to residue 1). Append the exact infinite itinerary of the target as the remaining tail. The allowed-label graph is complete within the corresponding step of the residue rule, so the final basin label can be prescribed as well.

Suppose V:X→R is continuous and nonincreasing on all actual positive Collatz edges, possibly except finitely many. By arbitrarily large witnesses it is nonincreasing on every edge of the closure. Use the preceding construction to reach any target starting arbitrarily close to any source in the nonzero shelves. Passing to the limit gives V(target)≤V(source); reversing their roles gives equality. **Every such V is constant on the eight nonzero shelves.** In particular a continuous strict descent proof cannot live just on the parity coordinates plus the digit-cube basin label. The unique residue-zero basin behaves differently (an odd step can exit, and no ordinary step from a nonzero residue can return). Any genuine positive cycle necessarily lies in nonzero residue shelves: it cannot contain only even steps, and any odd step exits residue zero permanently.

The signed affine length also has both signs on closed paths of this compactification: over the all-odd 2-adic fixed point −1 choose any basin of residue 2, giving a loop with log multiplier log(3/2)>0; over the all-even point 0, alternate a residue-1 label and residue-2 label, giving a two-edge loop of log multiplier −2 log 2<0. These need not be positive Collatz circuits. Adding a potential difference to the edge weight changes no closed-path sum and therefore cannot make these lengths uniformly signed on the closure. The genuine angular identity is useful precisely when its height correction is retained; compactifying away positive real scale introduces closed paths of opposite types. Thus a proof by angle deficits would need to rule out or control these artificial loops by keeping actual sizes or the accumulated threshold, rather than asserting global contraction of a finite phase model.

No Collatz conjecture is settled by these observations.

## 5. Exact numerical checks using the real defect

There are 43·2^(k−1) allowable triples (input address mod 2^k, source basin, target basin). At k=5 an independent scan witnesses all 688 of them by n=76576. This is a check of the construction, not its proof.

As a small self-contained illustration of the angle-deficit cycle test, a positive T_+ cycle of length k having r odd steps and minimum at least M would require
`3^r < 2^k  and  2^k M^r ≤ (3M+1)^r`.
This follows by comparing every odd correction with its value at M. For each r just test the least k such that 2^k>3^r, since increasing k only makes the second test harder. This avoids roundoff in a logarithmic estimate entirely. Exact powers give cutoff M=1193 for k≤100, with bottleneck (r,k)=(41,65), and cutoff M=99781 for k≤1000, with bottleneck (306,485). Thus any cycle of at most 1000 shortcut steps must contain a value below 99781. Exact iteration of all positive starts ≤99780 (the largest intermediate value was 785412368) reaches 1. Combined, this excludes nontrivial positive cycles of up to 1000 shortcut steps; much stronger cycle bounds are known. This check is included to demonstrate the real defect method, not a record cycle bound.

    def passes(K, M):
        for r in range(1, K + 1):
            k = (3**r).bit_length()
            if k > K:
                break
            if 2**k * M**r <= (3*M + 1)**r:
                return False
        return True
    assert passes(100,1193) and not passes(100,1192)
    assert passes(1000,99781) and not passes(1000,99780)
    known = {1}
    peak = 1
    for start in range(2,99781):
        x = start
        trace = []
        while x not in known:
            trace.append(x)
            peak = max(peak,x)
            x = (3*x+1)//2 if x%2 else x//2
        known.update(trace)
    assert peak == 785412368
