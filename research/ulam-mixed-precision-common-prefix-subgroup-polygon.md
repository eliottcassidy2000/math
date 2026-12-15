# The common-prefix entropy polygon with mixed prime-power precision

[The field rank polygon](https://github.com/eliottcassidy2000/math/blob/0d1974a80a5171248cb661664098b49570e204a5/research/ulam-optimal-common-prefix-entropy-rank-polygon.md) extends to arbitrary finite abelian marked fibers. The replacement for a span is a **named quotient**, not a collection of independently rounded digits. A single nested bank still attains the polygon after replication. For mixed primes the polygon separates over primary components, even against nonlinear reports that combine primes. This is a conditional finite-frame result, not a source construction or a general absolute shtuka.

## Exact statement

Let X be uniform on a finite abelian group G and let the marks be homomorphisms f_i:G→A_i with prices w_i≥0. An affine translate of this setup just adds constants. Let A_i^n be the n independent replicas of mark i. For a subgroup K≤G set

    c(K) = log |G/K|,
    v(K) = Σ_i w_i log (|f_i(G)|/|f_i(K)|).

In all formulas use the same entropy base. Let C(b) be the largest convex-mixture value of v(K) at mixture cost ≤b. Then every common report B, including nonlinear or randomized reports, satisfies

    Σ_i w_i I(A_i^n; B) ≤ n C(H(B)/n).

Revealing X mod K on a replica attains the point (c(K),v(K)). Time-sharing over replicas attains the polygon exactly when the needed mixture counts are integral, and to within max_K v(K) at every budget by rounding down within one segment. Thus the optimum normalized error tends to zero. The same bank serves all budgets: it is not necessary to repick a comparison at each entropy cutoff.

## Nonlinear upper bound: no field-rank assumption

The extremization below is the entropy form of a finite-group Hölder–Brascamp–Lieb bound; compare [Christ's subgroup formula](https://arxiv.org/abs/1307.8442). Here is a direct argument. For λ≥0 put F(P)=λH(P)−Σ_i w_i H(f_i P), and select an F-maximizer P of largest entropy (the finite simplex is compact). For independent U,V of law P and S=U+V, bijectivity of (U,V)↔(S,U) gives

    H(U)+H(V)=H(S)+H(U|S).
    H(f_i U)+H(f_i V)=H(f_i S)+H(f_i U|f_i S)
                      ≥ H(f_i S)+H(f_i U|S).

Hence 2F(P)≤F(law S)+E_s F(law(U|S=s))≤2F(P). So S also maximizes F. But H(S)≥H(S|V)=H(U), with equality forced by the choice of P. Thus S is independent of V, meaning that translates of P by all support elements of P coincide. The differences of those elements generate a subgroup K. P is supported on a single K-coset and invariant under K, hence uniform there. This proves the subgroup maximum without any linearization of the marks.

Apply this bound to the conditional law X|B, and use I(X;B)≤H(B). For one replica it gives Σ w_i I(f_i X;B)−λH(B)≤max_K(v(K)−λc(K)). For the tensor bound one can instead keep I(X;B) in place of H(B) and apply the one-replica inequality to the reports (B,X_1,…,X_{j−1}). Their costs sum to I(X^n;B) by independence and the chain rule. Their mark gains bound each I(A_i^n;B) from above because conditioning on prior inputs is stronger than conditioning on prior marks. Taking the sharp envelope over λ gives the stated inequality.

## Nested realization, and what the primes can share

Use the character group G^ and write L=K^⊥ and M_i=(ker f_i)^⊥. Then the cost is log |L| and the gain is Σ w_i log |L∩M_i|. Cost is modular on subgroups (meet is intersection, join is sum); each term in the gain is supermodular, since (L∩M_i)+(L'∩M_i)⊆(L+L')∩M_i. Therefore for λ≥μ the inclusion-maximal maximizers of v−λc and v−μc are nested. Indeed the meet at price λ and join at price μ have total objective at least the two original objectives; maximality at μ forces the join to be its original maximizer. At one price, the join of maximizers is a maximizer, proving the required largest maximizer exists.

Revealing the corresponding decreasing sequence of K-cosets one replica at a time yields one ordered bank along successive polygon segments. On a p-group refine the nested chain to prime-index steps. Each successive coset then has exactly p equiprobable lifts; arbitrary enumerations of those children give a bank of independent uniform p-ary symbols. These symbols are not presumed to be independent homomorphic coordinates. For λ>0 every optimizer L is already the sum of its intersections with the M_i: shrinking to that sum keeps the value and strictly lowers the cost unless nothing was removed.

Each L and M_i decomposes as a product of primary components; intersections, costs and gains separate over primes. Thus max_L(v−λc) is the sum of the primewise maxima at every price, and the global polygon is the budget-allocation envelope of the primewise polygons. Coding the report jointly across primes cannot raise this frontier for the uniform group experiment. This does not say prime-indexed source fibers are independent or give comparison maps between them.

## Exact finite optimum among homomorphic reports

[The field filtration argument](https://github.com/eliottcassidy2000/math/blob/8c8f8806ae0a2ec5dd8d00b8fcfb6a429d0e9431/research/ramanujan_ulam_common_prefix_finite_linear_nonlinear_gap.md) extends with no loss to prime powers. In (G^)ⁿ let L be the annihilator of the kernel of a joint homomorphic report. Write E_j for the first j factors and let D_j be the image of L∩E_j under projection to factor j. Then |L|=∏|D_j| by successive kernel-image sizes. For each i apply the same filtration to L∩M_iⁿ. Its successive images lie in D_j∩M_i, hence |L∩M_iⁿ|≤∏|D_j∩M_i|. The separate reports with duals D_j have exactly the original entropy and weakly improve every mark, not just the weighted objective. The finite homomorphic optimum is consequently the exact discrete allocation across subgroups. This does not constrain nonlinear reports to have equal-sized cells, and the cited field example shows why an entropy budget is not an alphabet-size budget.

## Rigidity away from breakpoints

Suppose λ>0 has a unique optimal K on the polygon's support line. Then **even a randomized report can attain the support line at n replicas only by giving exactly the coset of Kⁿ**, up to relabeling. Indeed the optimum has the same affine dependence on λ in a neighborhood, by finiteness of the subgroup list. This persists in the n-replica support problem by the tensor bound and product realization (equivalently use the one-replica posterior inequality additively before replacing I by H). Any entropy-functional maximizer in that neighborhood's center must therefore have entropy n log |K|: otherwise its line beats the optimum on one side. Any two maximizing subgroups must coincide, since their dual join is maximizing by supermodularity and a strict join would have a larger order. The product Kⁿ is thus the unique maximizing subgroup. For any maximizing law P, convolve it with the uniform law on Kⁿ. The same sum-and-conditioning argument with independent, now possibly different, maximizers proves that the convolution also maximizes. Its entropy is n log |K|, so equality in H(U+V)≥H(U+V|U)=H(V) implies that P is supported on one Kⁿ-coset. Its entropy then forces uniformity there. Equality for the report requires all its posteriors to have this form and H(B|Xⁿ)=0 (since λ>0). Consequently the cells are whole cosets, and two distinct cosets cannot be assigned the same report. At a price breakpoint the uniqueness premise fails: this is precisely where adaptive cells of different sizes can buy the interpolation value.

## An unequal-precision seam

Take G=Z/4×Z/2 with marks x and x+2y mod 4, each of price one. The common parity buys two bits of mark information for one bit of report. The polygon has vertices (0,0),(1,2),(3,4), with (2,3) attainable. The second stage cannot be read on G/2G by naively treating the output marks as just two parity rows: both reductions give x mod 2, while the full joint mark is injective. The exact object is the subgroup intersection with the *full* two marked character groups. A complete check of all 4,140 deterministic one-replica partitions of the eight states confirms the bound and the integer-budget values. The proof, not that enumeration, covers randomized reports and arbitrary replicas.

## Source interface and archive transfers

- The [divided-seam graph](https://github.com/eliottcassidy2000/absolute-shtuka/blob/884062885a1245409370b25ff60eef329bd0c8b0/sources/project11-divided-seam-as-marked-preimage.md) keeps x in p^n(L⊕O) and Jx−p^n z in p^(n+1)Z^m. With the joint integral frame supplied, at any fixed finite precision, simultaneous linear conditions cut out a finite affine coset (when nonempty). Keep z as a named output and translate by one solution before using the theorem. This works with other retained outputs at different depths, whose codomains may contain p²-torsion. It does not reconstruct the joint frame or justify uniform sampling of the actual source witness.
- [Marked lattice and one height](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates not throwing out Smith stages. Here even an exact first residue can miss a marked relation.
- [Unique auxiliary fibers in the PH track](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/ph-unique-fibers.md) motivates carrying the graph of the named output rather than just existence in the projection. This uses the same graph move, not a complexity reduction.
- [Local Ramanujan certificates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/ramanujan-local-gram.md) motivate keeping a local criterion distinct from a global witness. The primewise envelope is a finite comparison on a supplied uniform group, not arithmetic gluing.

## Replay (Node.js)

```javascript
const f=[x=>x%4,x=>(x%4+2*(x>>2))%4], n=8;
const plus=(x,y)=>(x+y)%4+4*((x^y)>>2);
const H=a=>{const c={};for(const z of a)c[z]=(c[z]||0)+1;
return Object.values(c).reduce((s,k)=>s-(k/a.length)*Math.log2(k/a.length),0);};
const X=Array.from({length:n},(_,j)=>j), marks=f.map(g=>X.map(g));
const pts=[];
for(let m=1;m<256;m+=2){
 const K=X.filter(x=>m>>x&1);
 if(!K.every(x=>K.every(y=>m>>plus(x,y)&1)))continue;
 pts.push([Math.log2(n/K.length),f.reduce((s,g)=>s+2-Math.log2(new Set(K.map(g)).size),0)]);
}
const C=b=>Math.min(2*b,1+b,4);
let count=0;const a=[0], best=[];
function run(k,m){
 if(k===n){count++;const b=H(a), v=marks.reduce((s,M)=>s+2+b-H(a.map((z,i)=>4*z+M[i])),0);
 if(v>C(b)+1e-10)throw Error([a,b,v,C(b)]);
 if(Math.abs(b-Math.round(b))<1e-10)best[Math.round(b)]=Math.max(best[Math.round(b)]??-1,v);
 return;}
 for(let z=0;z<=m+1;z++){a[k]=z;run(k+1,Math.max(m,z));}
}
run(1,0);
console.log({pts:pts.sort(),count,best});
```
