# Exact finite binary cover excess at every occurrence cap

This completes the parameter between [the occurrence-two result](https://github.com/eliottcassidy2000/math/blob/cd5b4c409ffe651759898d84e8c30724aa59f903/research/moonshine-wired-prime-power-occurrence-two-sharp-excess.md) and [Gauss's unrestricted finite profile](https://github.com/eliottcassidy2000/math/blob/9cc439fd594abdce543677c1d739d1c7d1022c90/research/gauss-wired-prime-power-exact-worst-cover-excess.md). Use the same gadget: rows are (P-1)-sets, binary capacity P=2^h>=4, ground set size q(P-1), minimum cover excess s=tau-q, universal unit and P-legs. Require each name to occur in at most D>=2 rows. Put B=(P-1)s. For positive s let b* be the least integer of parity s with
```
b* >= ceil(B/(D-1)),
b* >= 2 if s even, or >=3 if s odd.
```
Then the exact worst optimum at that s is
```
(P/2-1)s + max(0,(s-b*)/2).
```
At s=0 it is zero. In particular the extra binary loss at denomination two is absent for *every occurrence cap D<=P*, not just D=2. This is a worst-case theorem within the stated gadget, not a formula for arbitrary allowed matrices.

## The parity rank of overlaps

Fix a minimum cover of selected rows. Every selected row has a relative-private element. Each shared name among these rows gives a labeled hyperedge on its possible owner rows. The total vacancy mass is B=sum_e(|e|-1), and at each row there are at most P-2 shared-name incidences.

Choose an ordinary forest by taking at most one endpoint pair from each shared name. By [Edmonds' matroid intersection theorem](https://sites.math.washington.edu/~thomas/teaching/m514_web/50YearsIP.pdf#page=216) applied to the graphic matroid on the labeled pair multigraph and the partition matroid of one pair per name, the maximum forest size R is
```
R = min_partitions Pi [n-|Pi| + #{shared names meeting multiple parts}].
```
To see this exact specialization: any set Z of optional pairs induces a component partition with graphic rank n-|Pi|, and each shared name crossing Pi has an optional pair outside Z. Conversely, for a given Pi take all pairs inside its parts; the complementary partition rank equals the crossing count, and the graphic rank is at most n-|Pi|. The matroid-intersection min-max therefore gives the equality without assuming that a greedy hyperedge contraction is optimal.

For a part of size v, every shared name contained in it contributes at most (v-1)/v times its incidences, so the total within the part is at most (P-2)(v-1). Every crossing shared name contributes at most D-1. This proves
```
R >= B/max(P-2,D-1).
```
For each selected forest pair allow its name to be owned by only one of those two endpoints. Hold every other name assignment fixed. Switching the chosen endpoint toggles precisely the two named vacancy parities (all other associated rows keep their unassigned occurrence). Thus on each forest component any parity vector of the right total parity is attainable. At least v-1 odd vacancies can be prescribed on a v-vertex component, so b>=R overall.

If D<=P this gives b>=s, killing the scale-two deficit. If D>P it gives b>=ceil(B/(D-1)). Also b≡s mod 2, and Gauss's one- or two-transfer repair gives b>=2 at positive even s or b>=3 at odd s>=3. If the rank bound already achieves that small target no transfer is needed; otherwise use the parity repair and retain a b at least the required maximum. At s=1 the scale-two deficit vanishes regardless. It follows from the fixed-allocation digit formula that the scale-two deficit is at most max(0,(s-b*)/2), and the scales at four and above have total at most (P/2-1)s.

## Extremizers, with the occurrence cap enforced exactly

All rows below have two shared names and P-3 distinct private names. Hence every row is compulsory, every vacancy count is at most two, and scales D'=4,8,...,P all attain their elementary upper bounds. The overlap mass B fixes s provided B is the specified multiple of P-1.

- **Two-name component.** Take m rows carrying the same two shared names, with 2<=m<=D. The component has overlap mass 2(m-1), and its maximum b is exactly 2 (choose different owners).
- **Three-name odd component.** Use three shared names A,B,C and m rows, each carrying one of AB,AC,BC. Distribute the m rows as evenly as possible among the three types. For 3<=m<=floor(3D/2), each name occurs at most ceil(2m/3)<=D, and all three types appear. The overlap mass is 2m-3, and its maximum b is exactly 3: each row had two shared names, so odd vacancies are precisely rows owning an odd number of the three names. One can assign the names to three different rows by using the three distinct pair types.

For even s use b*/2 two-name components. Their independent overlap ranges realize all even masses from b* through b*(D-1), hence B. For odd s use one three-name component and (b*-3)/2 two-name components. The odd component realizes all odd masses from 3 through the largest odd integer not exceeding 3(D-1). This realizes all odd B from b* through the largest odd integer not exceeding b*(D-1). The definition gives both endpoint inequalities (including b*<=B for positive s, since P>=4). Hence a board with exact excess s and maximum odd vacancy count b* exists. At scale two its loss is exactly max(0,(s-b*)/2); at all larger scales the loss is fixed, proving sharpness.

The cap enters through a named pair per shared name, not just the number of rows. This is why the forest parity intervention can survive many-way overlap without treating it as independent edges, and why the three-name component is needed for sharp odd excess. No assertion is made about continuum or VOA data.
