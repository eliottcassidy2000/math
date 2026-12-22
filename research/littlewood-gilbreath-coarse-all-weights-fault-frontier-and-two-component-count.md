# All-weight coarse interval banks: a disconnected clean optimum, then a sharp fault frontier

This extends [Hardy's single-high fault law](https://github.com/eliottcassidy2000/math/blob/e7f3897a6eb13411376f17f2b467a2c0acf761d2/research/hardy-gilbreath-coarse-single-high-slot-exact-all-fault-budget.md) and [the fixed-weight restricted-cut theorem](https://github.com/eliottcassidy2000/math/blob/ebdc72437db277920d70d649ab414fb064ab19d3/research/littlewood-gilbreath-coarse-span-alias-cap-and-restricted-cut-distance.md). Let K≥2 compressed slots carry a binary word of known weight k, 0<k<K, s=min(k,K−k). A paid interval reports its number of ones modulo a uniform q≥2. Physical interval reads are distinct, with no bound on interval length. Trusted total means the two endpoint prefix sites are contracted; all K(K+1)/2−1 non-span intervals are available (parallel root contacts remain distinct). This is the unrestricted latent-word model, not an assertion about prime-only scalar apices.

The exact minimum number of reads for report distance d is:

    d=1: K−max(1,floor(K/(s+1))).
    2≤d≤K−1: ceil(Kd/2).
    d=K: (K−1)(K+2)/2, every available interval.
    d>K: impossible.

Thus the clean row genuinely depends on weight, but the positive-fault frontier is weight-independent. The proof below also counts the clean optimum in the two-component range.

## Clean: an Eulerian component-necklace condition

The preceding restricted-cut theorem says the only adverse cuts are those with at most 2s transitions along the natural cyclic order of K prefix vertices. In a paid graph with c connected components, an unseparated cut is precisely a union of components. Color the K prefix vertices by their graph components, forming a cyclic word. Join consecutive colors by one edge in a multigraph, omitting loops. Then the number of natural-order transitions of any union of components is exactly its cut size in this component-necklace graph.

Hence a disconnected clean bank succeeds iff its component-necklace graph has edge connectivity ≥2(s+1). In particular each component occurs in ≥s+1 cyclic runs, so each contains ≥s+1 prefix vertices, and c≤floor(K/(s+1)). At least K−c reads are required. For the upper bound take c=max(1,floor(K/(s+1))) distinct colors, repeat their fixed cyclic order s+1 times if c≥2, and put any leftover vertices adjacent to the last color. Every nontrivial union of colors has at least two transitions per period, hence at least 2(s+1) in total. Select any spanning tree within each color (all quotient pairs available). If c=1 simply choose one tree. This proves the optimum. At K divisible by s+1, c≥2, every optimal component has exactly s+1 nonadjacent occurrences; the component-necklace graph is a 2(s+1)-regular Eulerian multigraph with the stated connectivity. Conversely an Euler tour of any such multigraph gives an admissible component color word. Multiplying by physical spanning-tree lifts counts read banks, not just tours.

## Every higher fault distance

Singleton quotient cuts are always allowed (two transitions), so min degree≥d and read count≥ceil(Kd/2).

We give a complete-graph construction, using ordinary simple quotient edges and choosing any one of the actual endpoint lifts when needed. For even d=2r≤K−1, take the r-th power of the natural cycle, with edges from i to i+j mod K, 1≤j≤r. For any nontrivial subset S of the cycle, its cut size is Σ_(j=1)^r |S △ (S+j)|. If none of these shifts fixes S, each term is at least two. Otherwise let h≤r be the least positive shift fixing S. It divides K and is ≥2. Nonzero differences repeat K/h times and contribute ≥2K/h each. There are r−floor(r/h) such terms. Since K/h≥3, the sum is at least 6(r−floor(r/h))≥2r. For r≥2 it is actually ≥2r+2 in this periodic case. In the nonperiodic case, if all terms are exactly two, the shift-one count makes S a contiguous arc; shift two then has difference four unless S or its complement is a singleton. Consequently for r≥2 all non-singleton cuts have size ≥2r+2.

For odd d=2r+1≤K−1, add an antipodal matching for even K, or a minimum edge cover of the farthest-jump cycle for odd K. These edges are disjoint from the previous jump classes. All degrees rise to ≥d, and for r≥2 all nonsingleton cuts were already strictly large enough. For r=1 every previous size-two cut is a contiguous arc. The smaller arc has no internal farthest-jump edge, so the edge cover forces an extra crossing. The count is ceil(Kd/2). This is the usual Harary construction specialized to our physical quotient; the elementary cut argument above is included to make it self-contained.

At d=K every nonroot site has exactly K available incident reports, so all are mandatory. A cut of s' nonroot vertices in the full graph costs s'(K+1−s')≥K. Above K the nonroot singleton defeats every bank. The proof optimizes count, not maximum physical length (wraparound edges may be long). All cuts of the displayed simple-graph constructions checked through K=18.

## Exact multiplicity when just two clean components are optimal

Suppose 2(s+1)≤K<3(s+1), so the optimum K−2 reads has exactly two tree components. Mark the component containing root 0 by A, of size a, and its complement by B, size b=K−a. A valid two-color word must have j≥s+1 runs of each color. The number of such rooted patterns is

    (a/j) binom(a−1,j−1) binom(b−1,j−1).

Indeed choose positive compositions of a,b into j runs, and choose the distinguished run-start position on the K-cycle. Dividing by j removes the repeated choice of first A run. Among all such patterns fraction a/K contain the fixed root in A. The tree count on A is 2(a+1)^(a−2), since each root contact has two physical lifts; on B it is b^(b−2) by Cayley. Hence the number of named optimal banks is exactly

    Σ_(a=s+1)^(K−s−1) Σ_(j=s+1)^min(a,b)
      (a/j) C(a−1,j−1) C(b−1,j−1) · 2(a+1)^(a−2) b^(b−2).

For (K,s)=(4,1),(5,1),(6,2),(7,2),(8,2),(8,3),(9,3),(10,3),(10,4),
the counts are 2,36,24,984,29360,800,59560,2934480,54000. Exhaustive partition sums through K=16 agree. This supplies a different weight-sensitive enumeration from Lagrange's noncrossing-cumulant single-high result.

```js
const C=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x};
const wt=(a,b)=>2n*BigInt(a+1)**BigInt(a-2)*BigInt(b)**BigInt(b-2);
for(let K=4;K<=16;K++)for(let s=1;s<=K/2;s++)if(Math.floor(K/(s+1))===2){
 let formula=0n, brute=0n;
 for(let a=s+1;a<=K-s-1;a++){let b=K-a;
  for(let j=s+1;j<=Math.min(a,b);j++)formula+=BigInt(a)*C(a-1,j-1)*C(b-1,j-1)/BigInt(j)*wt(a,b);
 }
 for(let mask=1;mask<1<<(K-1);mask++){
  let S=[0,...Array.from({length:K-1},(_,i)=>mask>>i&1),0],b=S.reduce((a,v)=>a+v,0),a=K-b;
  if(a<s+1||b<s+1)continue;
  let j=S.slice(1).filter((v,i)=>v!==S[i]).length/2;if(j>=s+1)brute+=wt(a,b);
 }
 if(formula!==brute)throw Error([K,s]);
}
for(let K=2;K<=14;K++)for(let d=2;d<K;d++){
 const E=[];let r=Math.floor(d/2);
 for(let i=0;i<K;i++)for(let j=1;j<=r;j++)E.push([i,(i+j)%K]);
 if(d%2){let h=Math.floor(K/2);if(K%2===0)for(let i=0;i<h;i++)E.push([i,i+h]);
 else{let a=Array.from({length:K},(_,i)=>i*h%K);for(let i=0;i<K-1;i+=2)E.push([a[i],a[i+1]]);E.push([a[K-1],a[0]])}}
 if(E.length!==Math.ceil(K*d/2))throw Error("count");
 for(let m=1;m<1<<(K-1);m++)if(E.filter(([u,v])=>((m>>u)^(m>>v))&1).length<d)throw Error("cut");
}
```

## Three archived routes
- [Common-single Pfaffian odd necklaces](https://github.com/eliottcassidy2000/math/blob/3af7a4e9f572cced0f85cd25b73284e7383777b2/05-knowledge/results/common_single_anchor_pfaffian_odd_necklace_classification_20261210.md): run decomposition retains actual alternating subsequences, not just orbit size. In our component necklace the even change count is exactly a quotient cut.
- [October graph/Pythagorean arithmetic audit](https://github.com/eliottcassidy2000/math/blob/3af7a4e9f572cced0f85cd25b73284e7383777b2/05-knowledge/results/graph_pythagorean_20261018_arithmetic_audit.md): distinguished complete-graph shores give exact rank-one polarization, not an unmarked graph equivalence. Likewise root-shore placement changes tree multiplicity even with equal size.
- [July THM-2531 prime-necklace guard boundary selector](https://github.com/eliottcassidy2000/math/blob/3af7a4e9f572cced0f85cd25b73284e7383777b2/01-canon/theorems/THM-2531-prime-necklace-guard-boundary-selector.md): a physical first domain wall survives only with full named mask. Here colored transitions must survive every union of components. An Eulerian quotient offers the exact combinatorial condition, not a global arithmetic proof.

Next: count arbitrary optimal clean component-necklaces via edge-connected Eulerian multigraphs; impose physical width restrictions; then test actual prime magnitude/apex constraints.
