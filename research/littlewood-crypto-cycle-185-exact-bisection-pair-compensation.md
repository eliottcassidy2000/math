# 185 — Exact balanced-pair compensation is a fractional perfect matching problem

Cycle 3/223, 2026-12-23. [Pinned source 185](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000185-minimum-bisection-no-ptas). Read all seven substantive TeX sections: intro, gadget, scattering, remarks, pcp, parity, graph. Source reduces parity violations to cut size plus separated-pair count; scattering with low-degree PCP cubes preserves honest parity and nearly mixes all pairs; balanced cuts remove the approximately constant pair term. We ask when it can be removed EXACTLY by nonnegative extra pair edges, and minimum total compensating weight. This is not a more efficient hardness reduction or a formal Lean check.

## 1. Rigidity of a perfectly constant balanced cut

Let n=2m>=4, symmetric off-diagonal real pair weights w_ij. Every m/m cut has the same weight iff there are numbers a_i with w_ij=a_i+a_j (i!=j).

Proof: fix distinct i,j and divide remaining indices into A,B of size m-1. Swap i,j in the cut {i} union A vs {j} union B. The change in cut equals, up to sign, sum_{k in A}(w_ik-w_jk)-sum_{k in B}(w_ik-w_jk). Constancy makes these sums equal for every A. By exchanging one element of A with one of B, w_ik-w_jk is independent of k outside i,j. Therefore every quadrangle has equal opposite-pair sums: w_ik+w_jl=w_il+w_jk when i,j,k,l are all different. Choose a_1=(w_12+w_13-w_23)/2, a_2=w_12-a_1, a_3=w_13-a_1; for i>=4 take a_i=w_1i-a_1. The quadrangle identities give w_ij=a_i+a_j for all remaining pairs. Conversely each vertex appears in exactly m crossing pairs, so any balanced cut has value m sum_i a_i. Potentials are unique for n>=3.

For unweighted binary w, this leaves exactly empty, complete, star, complement of star: if two potentials differ, their difference is 1 up to sign (compare to a third vertex), so only two distinct values are possible; they cannot each occur twice because their within-class pair weights would differ by 2. Therefore one exceptional vertex and a common value on all others. There are 2n+2 such graphs. Direct enumeration of all 64 graphs at n4 and 32768 at n6 yields 10 and 14. A regular graph with constant balanced cut has equal a_i because degrees=(n-2)a_i+sum a, so a nonempty unweighted regular one must be complete. Source 185's approximate pair mixing is genuinely weaker than exact uniform balanced-cut weight.

## 2. Sharp extra pair-weight cost

Now w_ij>=0 counts weighted co-occurrences of variables in parity equations (same-variable pairs removed as they never cross). We may add nonnegative edges x_ij to make w+x have constant balanced-cut weight. Any such addition by part 1 is x_ij=a_i+a_j-w_ij with a_i+a_j>=w_ij.

Total added weight equals (n-1)sum_i a_i - sum_{i<j}w_ij. Minimize the free real potentials; its linear programming dual is

    M = max sum_{i<j} w_ij y_ij
        subject to y_ij>=0, sum_{j!=i} y_ij=1 for all i.

This is maximum-weight fractional perfect matching on the complete graph. The primal is feasible by taking all a large; a perfect matching makes the dual feasible. Both finite optima are equal by LP duality. Thus the exact added weight is (n-1)M-sum w, and the resulting constant pair cost is mM. This is sharper than adding each pair up to a uniform global maximum weight, while retaining exact cancellation of the pair term.

An extreme dual consists of disjoint single edges of weight y=1 and odd cycles of weight y=1/2. Indeed degree-one support forces isolated unit edge. Other components have minimum degree two; if edges exceed vertices, a nonzero linear dependency of the degree constraints allows a small two-sided perturbation, contrary to extremality. Otherwise the component is a cycle. An even cycle also has alternating perturbation; odd cycle has unique half solution. This is the precise odd-cycle/Moore-pair threshold in this optimisation model.

For two disjoint unit triangles on six sites, M=3 whereas any integral perfect matching has weight at most2. The sharp balanced completion adds 9 units of edge weight, final pair term constant9. Replacing fractional perfect matching by ordinary perfect matching would wrongly predict a lower price.

## 3. The integral correction adds a second parity obstruction

If w_ij and x_ij are integral, every sum a_i+a_j must be integral. Comparing differences through a third vertex, all potentials have the same fractional part; twice this part is integral. Thus either all potentials are integers or all are half-integers. Conversely either choice suffices for edge integrality. Real optimum need not satisfy either common phase even if individual potentials are half integral.

Exact family: let w be supported on disjoint odd cycles, each with positive integer constant weight t_C, and disjoint unit or positively weighted single edges (each edge constant t_E); n even. Let c_even,c_odd count cycles whose weights are even or odd. The real optimum

    M = sum_C |C| t_C/2 + sum_E t_E.

Dual puts half on all cycle edges and one on the disjoint single edges; primal a_i=t_C/2 or t_E/2 matches. In the common integer phase, an odd-weight odd cycle requires increment at least 1/2 above its real bound, since sum a_i integer. That bound is achievable by setting a_i=t_C/2 plus or minus 1/2 with negative signs on a maximum independent set of the odd cycle; every edge sum meets t_C, and there is exactly one more positive than negative. For the half-integer phase, exactly even-weight cycles pay the analogous 1/2 toll. Weighted single edges allow either common phase at no increment: for a mismatched phase use t_E/2 +/-1/2. All potentials can be nonnegative since all positive weights >=1, so the cross-component zero constraints hold. Consequently the exact integral optimum is

    M_int = M + (1/2) min(c_even,c_odd);
    added integral weight = (n-1)M_int - sum w.

For four triangles with weights (1,1,2,2), n=12, M=9, M_int=10 and sum w=18. Real added weight81; integral added weight92. For two cycles of lengths 27 and125 with weights1 and2, n=152, M=138.5, M_int=139: the common phase costs 1/2 in potentials or 75.5 extra in total edge capacity. (An actual integer completion has an integer total edge weight; the real optimum may be fractional.)

This is a genuine global phase compatibility test, not a claim that the integer dual optimizer is just a perfect matching for arbitrary input.

## 4. Replay of small rigidity census

```js
for(let n of [4,6]){
 let e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);
 function pop(x){let k=0;while(x){x&=x-1;k++}return k}
 let b=[];for(let x=0;x<1<<n;x++)if(pop(x)===n/2){
  let mask=0;e.forEach(([i,j],k)=>{if((x>>i&1)!==(x>>j&1))mask|=1<<k});b.push(mask)}
 let c=0;for(let g=0;g<1<<e.length;g++)if(b.every(m=>pop(g&m)===pop(g&b[0])))c++;
 console.log(n,1<<e.length,c)
}
```

## 5. Archive joins and boundary
- [Petersen higher-cover odd-orbit rounding](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/petersen_higher_cover_odd_orbit_rounding_20261211.md) gives weighted matching rounding loss controlled by odd sheet orbits. Here the half-integral odd cycles govern exact balanced-cut compensation and the separate common phase is new.
- [October native Collatz interval matching](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/collatz_interval_matching_20261016d.md) distinguishes an honest local matching along a named annular row from universal cancellation; exact pair balancing similarly demands a global certificate, not a pair count alone.
- [Three leaves on a triangle give period four](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/tournament_dictionary_odd_cycle_leaf_pair_panel_period_four_20261211.md) uses fractional matching plus marked pair parity; here integral completion is sensitive to the common phase of all odd cycles, not solely their lengths.
- Fermat's earlier source-185 star curvature tariff measures local parity gadget size; exact compensating pair costs are a different optimisation, and may be much too expensive to preserve the original approximation gap.

Next: try to bound M minus an average co-occurrence degree when the source's approximate mixing is given; exact compensation might enlarge the fixed cost and worsen the gap. No unconditional P vs NP separation, Collatz or tournament conjecture proof.
